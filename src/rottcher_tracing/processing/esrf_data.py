"""
Scripts for structuring and processing data from .h5-files containing synchrotron WAXS and XRF data
Created in 2025
@author: Nico Röttcher
"""


import h5py
import numpy as np
import pandas as pd
import warnings
import os
from pathlib import Path
import json
from typing import (
    Any,
    Dict,
    Optional,
    Union,
    List,
)
from collections import defaultdict

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib
import matplotlib.patches as patches
from decimal import Decimal
import scipy.integrate
from matplotlib import colors
import cmcrameri.cm as cmc


from rottcher_tracing import analysis_parameters, tools
from rottcher_tracing import config
paths=config.load_paths()
from rottcher_tracing.processing import electrochemistry, cell_beam_crossing
from rottcher_tracing.plotting import  plot


def name_peak_to_material(name_peak):
    return name_peak.split('_')[0]


def material_to_name_peaks(material):
    return [name_peak for name_peak in analysis_parameters.dict_waxs_peak_integration.keys() if
            name_peak.startswith(material)]


def get_integrate_col_name(
        name_col_base,
        name_peak=None,
        discarded: bool = False,
        param: Optional[str] = None,
        return_base_only: bool = True,
):
    if name_peak is None:
        if return_base_only:
            return f'{name_col_base}_integrate'
        else:
            raise ValueError('name_peak must be given or return_base_only=True')
    elif discarded:
        return f'{name_col_base}_integrate_{name_peak}_discard'
    elif param is not None:
        return f'{name_col_base}_integrate_{name_peak}_param_{param}'
    else:
        return f'{name_col_base}_integrate_{name_peak}'


def colname_add_subscript(
        colname,
        subscript,
        remove_unit=False,
):
    """
    add subscript to column name. So that: column_subscript__unit --> column_subscript_anothersubscript__unit
    :param colname: str
        name of the column
    :param subscript: str
        subscript to be added
    :return: str
        column name with subscript before the unit separator '__'
    """
    return (
        colname.split("__")[0]
        + "_"
        + subscript
        + ("__" + "__".join(colname.split("__")[1:]) if not remove_unit else '')
    )


def element_name_from_column(col):
    if col == 'scaled_detdio':
        return 'beam'
    name = col.split('_integrate_')[1].split('_')[0].rstrip('1234567890.C')  # C because PtC --> Pt
    if name == 'Water':
        return 'H$_2$O'
    return name


def which_waxs_xrf_from_column(col):
    if 'fx_det0' in col:
        return 'xrf'
    elif 'intensity' in col:
        return 'waxs'
    else:
        return None

def timesync(
        df,
        time_col,
):
    return (
       df[time_col]
       - df.join(
           analysis_parameters.series_t_abs0__timestamp,
           on='id_sample',
        ).t_abs0__timestamp
        ).dt.total_seconds() / 60


def read_h5param(
        h5_file,
        name_scan,
        path_to_param,
        ignore_warning_param_not_found=False,
):
    param_name = path_to_param.split('/')[-1]
    try:
        value = h5_file[name_scan][path_to_param][()]
        keys = [key for key, value in h5_file[name_scan][path_to_param].attrs.items()]
        if 'units' in keys:
            unit = h5_file[name_scan][path_to_param].attrs['units']
            param_name = param_name + '__' + unit
        elif param_name == 'sampy':  # somehow unit of sampy changed during sample_0002 from NaN to mm to NaN
            unit = 'mm'
            param_name = param_name + '__' + unit
        else:
            unit = None
        # print(value, type(value),)

    except KeyError as e:
        if not ignore_warning_param_not_found:
            warnings.warn(f'For scan {name_scan} not found parameter: {path_to_param}')
        value = np.nan  # np.array([])
        unit = None

    return param_name, value, unit


class h5Data:
    def __init__(
            self,
    ) -> None:
        # self.samples = samples
        self.path_to_raw_data = paths.path_to_raw_data
        self.path_to_processed_data = paths.path_to_processed_data
        self.path_to_pkl_data = Path(paths.path_to_pkl_data,)
        self.path_to_sample_origin_position_json = paths.path_to_sample_origin_position_json
        self.path_to_temp_data = paths.path_to_temp_data
        self.path_to_gas_events_xlsx = paths.path_to_gas_events_xlsx
        self.timezone = config.timezone_measurements
        self.dict_land_channel = analysis_parameters.dict_land_channel

        # How to handle h5 data:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)
        self.h5_data_columns = self.h5_data_columns.loc[lambda df: df.exclude == 0]

        self.df_scans_params = self.h5_data_columns.loc[lambda df: df.col_df_scans == 1].col_name.tolist() \
                               + ['name_scan']  # calculated columns during add_sample
        # ['name_scan', 'title', 'att', 't_start__timestamp', 't_end__timestamp', 'end_reason',
        #                    'ny__mm', 'sampy__mm', 'h1tz__mm', 'fzh__mm', 'nth', 'nai', 'h1ry__deg']
        self.df_positions_params = self.h5_data_columns.loc[lambda df: df.col_df_positions == 1].col_name.tolist()
        #    ['t__s', 'ny__mm', 'sampy__mm', 'h1tz__mm', 'fzh__mm', 'p3_bkg', 'fx_det0_Ir64', 'p3_Ir_2',
        #                            'p3_Ir_3', 'scaled_mondio']
        # self.df_xrf_params = ['fx_det0']  # 'energy??'
        # self.df_waxs_integrated_params = ['q__A^-1', 'intensity', 'intensity_errors']
        # self.df_positions_params = self.df_positions_params+self.df_xrf_params+self.df_waxs_integrated_params

        self.norm_params = self.h5_data_columns.loc[lambda df: df.normalize == 1].col_name.tolist()
        #    ['fx_det0', 'intensity', 'intensity_errors',
        #                    'p3_bkg', 'fx_det0_Ir64', 'p3_Ir_2', 'p3_Ir_3']

        # stored as json: self.df_samples.fixed_motors is an array --> easier to store in json than csv
        self.df_samples = pd.DataFrame()
        self.load_df_samples()
        # self.df_samples = pd.read_csv(self.path_to_sample_origin_position, index_col='id_sample')
        # pd.DataFrame([],index=pd.Index([], name='id_sample'))
        self.df_scans = pd.DataFrame([],
                                     columns=self.df_scans_params,
                                     index=pd.MultiIndex(levels=[[], []],
                                                         codes=[[], []], names=['id_sample', 'id_scan']),
                                     dtype=np.float64)
        self.df_positions = pd.DataFrame([],
                                         columns=self.df_positions_params,
                                         # + self.df_xrf_params
                                         # + self.df_waxs_integrated_params,
                                         index=pd.MultiIndex(levels=[[], [], []],
                                                             codes=[[], [], []],
                                                             names=['id_sample', 'id_scan', 'id_position']),
                                         dtype=np.float64)
        """
        self.df_xrf = pd.DataFrame([], 
                                    columns=self.df_xrf_params, 
                                    index=pd.MultiIndex(levels=[[],[],[],[]], 
                                                        codes=[[],[],[],[]], 
                                                        names=['id_sample', 'id_scan', 'id_position', 'id_xrf']))
        self.df_waxs_integrated = pd.DataFrame([], 
                                               columns=self.df_waxs_integrated_params, 
                                               index=pd.MultiIndex(levels=[[],[],[],[]], 
                                                                    codes=[[],[],[],[]], 
                                                                    names=['id_sample', 'id_scan', 'id_position', 'id_q']),
                                               dtype=np.float64)
        """
        self.df_input_params = self.h5_data_columns.col_name.tolist()
        """
        self.df_input = pd.DataFrame(
            [],
            columns=['name_scan'] + list(self.df_input_params.keys()),
            index=pd.MultiIndex(levels=[[], []],
                                codes=[[], []],
                                names=['id_sample', 'id_scan'])
        )
        """
        self.df_data_Temp_cols = ['Timestamp', 'T__degC', 'serial_number']
        self.df_data_Temp = pd.DataFrame(
            [],
            columns=self.df_data_Temp_cols,
            index=pd.MultiIndex(
                levels=[[], [], []],
                codes=[[], [], []],
                names=['id_sample', 'electrode', 'id_Temp']),
        )

        self.df_gas_events = ['Timestamp_str',	'gas',	'flowrate__mL_min',	'command',	'comment']
        self.df_gas_events = pd.DataFrame(
            [],
            columns=self.df_data_Temp_cols,
            index=pd.MultiIndex(
                levels=[[], [],],
                codes=[[], [],],
                names=['id_sample', 'id_event']),
        )

        self.ec = electrochemistry.eclab_batch()

    def get_h5file_path(
            self,
            name_sample_file,
            n_file='0001',
            data_type: str = 'raw',
            print_path: bool = False,
    ):
        """
        data_type: one of ['raw', 'processed']
            Processed data contains partially links to raw data but not for all parameter
        """
        data_folder = {'raw': self.path_to_raw_data,
                       'processed': self.path_to_processed_data,
                       }[data_type]

        # for sample in self.samples:
        # print(f'{}')
        path_h5file = data_folder / name_sample_file / (name_sample_file + '_' + n_file) / (
                name_sample_file + '_' + n_file + '.h5')
        if print_path:
            print(path_h5file)
        if not path_h5file.exists():
            raise FileNotFoundError(f'Can\'t find {path_h5file}')
        return path_h5file
        #h5file = h5py.File(path_h5file, mode)
        #return h5file

    def update_sample_origin_position(
            self,
            id_sample,
            print_choice=True,
    ):
        print('Get most used positions and take as origin')

        df_samples_selected = self.df_samples.loc[lambda df: df.index == id_sample].copy()

        fixed_motors = df_samples_selected['motors_fixed'].values[0]
        print(df_samples_selected['motors_fixed'].values[0]) if print_choice else ''
        used_positions = self.df_scans.assign(counts_used=1).loc[
            lambda df: df.index.get_level_values('id_sample') == id_sample].groupby(fixed_motors)[
            ['counts_used']].count()  # .rename(columns={'id_sample':'counts_used'})
        selected_position = used_positions.idxmax()
        used_positions.loc[selected_position, 'selected_positions'] = True
        if print_choice:
            display(used_positions)
            display(selected_position.values)

        set_motors = {}
        for motor, position in zip(fixed_motors, selected_position.values[0]):
            # print(position)
            if motor + '_0' in self.df_samples.columns:
                manual_value = self.df_samples.loc[lambda dfx: dfx.index == id_sample, motor + '_0'].iloc[0]
                # print(f'manual value {manual_value}', self.df_samples[motor + '_0'])
                if not np.isnan(manual_value):
                    if manual_value != position:
                        print(
                            f'{motor}_0 manually set to {manual_value} skipped setting to most used position {position}')
                    else:
                        print(f'{motor}_0 manually set to most used position {position} == {manual_value}')
                    continue
            self.df_samples.loc[lambda df: df.index == id_sample, motor + '_0'] = position
            set_motors[motor] = position
        if len(set_motors.keys()) > 0:
            print("set aligned motor position")
            [print(f"'{motor}_0': {position},") for motor, position in set_motors.items()]

    def load_json_samples(self):
        with open(self.path_to_sample_origin_position_json, 'r') as openfile:
            json_object = json.load(openfile)
        return json_object

    def update_df_samples(self, dict_sample):
        dict_former = self.load_json_samples()
        if any([key in dict_former.keys() for key in dict_sample.keys()]):
            display(dict_former)
            while True:
                given_input = input('Key already exists. \n   0: Cancel \n   1: Overwrite\n')
                if given_input == '0':
                    raise ValueError('Stoppes')
                elif given_input == '1':
                    break
                else:
                    print('Retry not a possible answer')

        dict_updated = {**dict_former,
                        **dict_sample  # overwrite if existing
                        }
        # Serializing json
        json_object = json.dumps(dict_updated, indent=4)

        # Writing to sample.json
        with open("sample_origin_position.json", "w") as outfile:
            outfile.write(json_object)

        self.load_df_samples()
        if len(dict_sample.keys()) == 1 and len(self.df_scans.index) > 0:
            id_sample = list(dict_sample.keys())[0]
            print(f'Run update_df_scans_from_df_samples(id_sample="{id_sample}")')
            self.update_df_scans_from_df_samples(id_sample=id_sample)

    def load_df_samples(self, ):
        json_object = self.load_json_samples()
        self.df_samples = pd.DataFrame.from_dict(json_object, orient='index')
        # self.df_samples.index = self.df_samples.index.astype(int)
        self.df_samples.index.name = 'id_sample'
        self.df_samples = self.df_samples.sort_index()

    def update_df_scans_from_df_samples(self, id_sample):
        for col_name in self.df_samples.columns:
            if col_name.startswith('name_scan_'):
                col_name_short = col_name.replace('name_scan_', '')
                # for index, row in self.df_samples.iterrows(): # multiple samples at one time
                if id_sample in self.df_samples.index:
                    if isinstance(self.df_samples.loc[id_sample, col_name], list):
                        # reset all scans first
                        self.df_scans.loc[lambda df: ((df.index.get_level_values('id_sample') == id_sample)
                        ), col_name_short] = False
                        # then set true which are wanted
                        for value in self.df_samples.loc[id_sample, col_name]:
                            # print(value)
                            self.df_scans.loc[lambda df: ((df.index.get_level_values('id_sample') == id_sample)
                                                          & (df.name_scan == value)
                                                          ), col_name_short] = True

    def add_Temp_data(
            self,
            id_sample: [str] = None,
    ):

        Temp_files = {'Anode': 'Log_Anode.txt', 'Cathode': 'Log_Cathode.txt'}

        id_samples = self.df_scans.index.get_level_values('id_sample').unique() if id_sample is None else [id_sample]

        for id_sample in id_samples:
            name_sample_esrf = id_sample.split('_')[1]

            if (self.path_to_temp_data / name_sample_esrf).exists():
                for electrode, Temp_file in Temp_files.items():
                    Temp_file_path = self.path_to_temp_data / name_sample_esrf / Temp_file
                    if (Temp_file_path).exists():
                        print(f'Read Temp file: {Temp_file_path}')
                        data_Temp = pd.read_csv(
                            Temp_file_path,
                            header=0,
                            encoding='ISO-8859-1',
                            names=['id_Temp'] + self.df_data_Temp_cols,
                            # ['id_Temp', 'Timestamp', 'T__degC', 'serial_number']#f'T_{electrode}__degC'
                        )
                        data_Temp.loc[:, 'id_sample'] = id_sample
                        data_Temp.loc[:, 'electrode'] = electrode
                        data_Temp.loc[:, 'Timestamp'] = pd.to_datetime(data_Temp.Timestamp).dt.tz_localize(
                            'Europe/Berlin')  # overwriting columns doesnt change type from object to datetime??
                        data_Temp = data_Temp.set_index(['id_sample', 'electrode', 'id_Temp'])

                        data_Temp_other = self.df_data_Temp.loc[lambda df: ~(
                                        (df.index.get_level_values('id_sample') == id_sample)
                                        & (df.index.get_level_values('electrode') == electrode)
                                ), :]

                        if len(data_Temp_other.index) == 0:
                            self.df_data_Temp = data_Temp.copy()  # init
                        else:
                            self.df_data_Temp = pd.concat([
                                data_Temp_other,
                                data_Temp
                            ])

        if len(self.df_data_Temp.index) == 0:
            print('No temperature data for selected sample found.')
            return None

        for index, row in self.df_scans.iterrows():
            self.df_data_Temp.loc[lambda df:
                                  ((df.index.get_level_values('id_sample') == index[0])
                                   & (df.Timestamp >= row.t_start__timestamp)
                                   & (df.Timestamp <= row.t_end__timestamp)
                                   ), 'id_scan'] = index[1]
        df_convert_T = self.df_data_Temp.groupby(['id_sample', 'id_scan', 'electrode']).T__degC.agg(
            ['mean', 'std']).unstack()
        if len(df_convert_T) == 0:
            print('No temperature data for selected scans found.')
            return None
        df_convert_T.columns = [f'T_{name_col[1]}{"_" + name_col[0] if name_col[0] != "mean" else ""}__degC' for
                                name_col in df_convert_T.columns]
        self.df_scans = self.df_scans.drop(columns=df_convert_T.columns, errors='ignore').join(df_convert_T)
        if any([col not in self.df_scans.columns for col in df_convert_T.columns]):
            if not all([col not in self.df_scans.columns for col in df_convert_T.columns]):
                warnings.warn('Temp data only partially initialized')
            self.df_scans.loc[:, df_convert_T.columns] = np.nan
        self.df_scans.update(df_convert_T)
        self.df_scans.loc[lambda df: df.T_Anode__degC > 50, 'Anode_heated'] = True
        self.df_scans.loc[lambda df: df.T_Cathode__degC > 40, 'Cathode_heated'] = True

    def add_Gas_data(
            self,
            id_sample: [str] = None,
    ):
        self.df_gas_events = pd.read_excel(self.path_to_gas_events_xlsx).set_index('id_event')
        self.df_gas_events.loc[:, 'Timestamp'] = pd.to_datetime(self.df_gas_events.Timestamp_str).dt.tz_localize(
            'Europe/Berlin')

        id_samples = self.df_scans.index.get_level_values('id_sample').unique() if id_sample is None else [id_sample]

        # for id_sample in id_samples:
        for index, row in self.df_scans.iterrows():
            df_prev_events_start = self.df_gas_events.loc[lambda df:
                                                          ((df.id_sample == index[0])
                                                           & (df.Timestamp <= row.t_start__timestamp)
                                                           ), :]
            df_prev_events = self.df_gas_events.loc[lambda df:
                                                    ((df.id_sample == index[0])
                                                     # &(df.Timestamp >= row.t_start__timestamp)
                                                     & (df.Timestamp <= row.t_end__timestamp)
                                                     ), :]
            if len(df_prev_events.index) == 0:
                print(f'No gas data found for {index}. Skipped and continue with next scan')
                #return None
                continue

            if len(df_prev_events_start.index) != len(df_prev_events.index):
                raise ValueError('Gas changed during scan')

            if len(df_prev_events.index) == 1:
                row_prev_gas_type_change = df_prev_events.iloc[-1]
                row_prev_gas_flowrate_change = df_prev_events.iloc[-1]
            else:
                row_prev_gas_type_change = df_prev_events.loc[
                    # first row of rows with same gas as last and after the last row with other gas
                    lambda df: df.index > df_prev_events.loc[
                        # last row of gas which is not the current
                        lambda df_last_other_gas: df_last_other_gas.gas != df_last_other_gas.gas.iloc[-1]
                    ].index[-1]
                ].iloc[0]
                row_prev_gas_flowrate_change = df_prev_events.loc[
                    # first row of rows with same gas as last and after the last row with other gas
                    lambda df: df.index > df_prev_events.loc[
                        # last row of gas which is not the current
                        lambda df_last_other_gas: df_last_other_gas.flowrate__mL_min !=
                                                  df_last_other_gas.flowrate__mL_min.iloc[-1]
                    ].index[-1]
                ].iloc[0]

            # df_scans information
            self.df_scans.loc[index, 'Cathode_gas_type'] = df_prev_events.gas.iloc[-1]
            self.df_scans.loc[index, 'Cathode_gas_flowrate__mL_min'] = df_prev_events.flowrate__mL_min.iloc[-1]
            self.df_scans.loc[index, 'Cathode_gas_since_last_event__s'] = pd.Timedelta(
                row.t_start__timestamp - df_prev_events.Timestamp.iloc[
                    -1]).total_seconds()  # derived from t_start__timestamp - event_timestamp
            self.df_scans.loc[index, 'Cathode_gas_type_since__s'] = pd.Timedelta(
                row.t_start__timestamp - row_prev_gas_type_change.Timestamp).total_seconds()  # derived from t_start__timestamp - event_timestamp
            self.df_scans.loc[index, 'Cathode_gas_flowrate_since__s'] = pd.Timedelta(
                row.t_start__timestamp - row_prev_gas_flowrate_change.Timestamp).total_seconds()  # derived from t_start__timestamp - event_timestamp

        # df_positions - position specific information
        # excluded 'Cathode_gas_type', 'Cathode_gas_flowrate__mL_min', join later if necessary
        gas_cols = ['Cathode_gas_since_last_event__s', 'Cathode_gas_type_since__s', 'Cathode_gas_flowrate_since__s']
        for gas_col in gas_cols:
            self.df_positions.loc[:, 't_' + gas_col] = \
                self.df_positions.drop(columns=[gas_col], errors='ignore').join(self.df_scans[gas_col])[
                    gas_col] + self.df_positions.t__s

    def add_ec_data(
            self,
            id_sample: [str] = None,
    ):
        if id_sample is None:
            id_samples = self.df_samples.index.get_level_values('id_sample').values
        else:
            id_samples = [id_sample]

        for id_sample in id_samples:
            path = paths.path_to_ec_data / self.df_samples.loc[lambda df: id_sample, 'name_sample']
            if not path.is_dir():
                print(f'No electrochemsitry found for {id_sample}')
                continue
            self.ec.add_sample_data(
                path=path,
                id_sample=id_sample,
                timezone=self.timezone,
            )

    def load_raw_data(
            self,
            id_sample: str,
            id_scan: int,
            id_position=None,  # None = all
            selector: bool = None,
            which_waxs_xrf='waxs',
    ):
        """
        Example:    load_raw_data(
                        self,
                        id_sample='1_X1',
                        id_scan=178,
                        id_position=[9],  # None = all
                        which_waxs_xrf='xrf',
                    )
        Args:
            id_sample:
            id_scan:
            id_position:
            selector:
            which_waxs_xrf:
        Returns: None

        """
        if isinstance(id_scan, list):
            for id_scan_single in id_scan:
                self.load_raw_data(
                    id_sample=id_sample,
                    id_scan=id_scan_single,
                    id_position = id_position,  # None = all
                    selector = selector,
                    which_waxs_xrf = which_waxs_xrf,
                )
            return None

        print(f'Load raw data for {id_sample}, {id_scan}, {id_position}')
        if id_position is None:
            selector = self.selector_df_positions(id_sample=id_sample, id_scan=id_scan, selector=selector)
            ids_position = self.df_positions[selector].index.get_level_values('id_position')
        elif isinstance(id_position, int) or isinstance(id_position, np.int64):
            ids_position = [id_position]
        else:
            ids_position = id_position



        h5_file_raw = h5py.File(
            self.get_h5file_path(
                name_sample_file=self.df_samples.loc[id_sample, 'name_sample'],
                n_file=self.df_samples.loc[id_sample, 'n_file'],
                data_type='raw' if which_waxs_xrf=='xrf' else 'processed',
            ),
            'r'
        )
        name_scan = self.df_scans.loc[(id_sample, id_scan)].name_scan

        cols = {
            'waxs': ['q__A^-1', 'intensity'],
            'xrf': [
                'fx_det0',
                'id_xrf',  # must be afterwards to be created
            ],
        }[which_waxs_xrf]

        for col in cols:
            if col == 'id_xrf':
                for id_position in ids_position:
                    index = (id_sample, id_scan, id_position)
                    value_pos = np.arange(len(self.df_positions.loc[index, 'fx_det0']))
                    #display(value_pos)
                    self.df_positions.loc[[index], col] = pd.Series([value_pos],
                                                                    index=pd.MultiIndex.from_tuples([index, ], names=(
                                                                    'id_sample', 'id_scan', 'id_position')))#.astype(int)
                continue
            else:
                #print(f'read {col} from {self.h5_data_columns.loc[lambda df: df.col_name == col].h5_path}')
                param_name, value, unit = read_h5param(
                    h5_file=h5_file_raw,
                    name_scan=name_scan,
                    path_to_param=self.h5_data_columns.loc[lambda df: df.col_name == col].h5_path.iloc[0],
                )

                for id_position in ids_position:
                    # display(value[id_position])
                    index = (id_sample, id_scan, id_position)
                    # display(index)
                    # display(pd.Series([value[id_position]], index=pd.MultiIndex.from_tuples([index, ], names=('id_sample', 'id_scan', 'id_position'))))
                    if isinstance(value, float):
                        if np.isnan(value):
                            #warnings.warn(f'For {index},{col} value is nan')
                            self.df_positions.loc[[index], col] = np.nan
                        else:
                            raise ValueError(f'value {value} must not be float?')
                    elif id_position > len(value)-1:
                        warnings.warn(f'For {index}, {col} less values recorded then expected, '
                                      f'id_position {id_position} too large')
                    elif col == 'q__A^-1':
                        # 'q__A^-1' not an array of arrays for each position, just array same for all positions
                        self.df_positions.loc[[index], col] = pd.Series([value],
                                                                    index=pd.MultiIndex.from_tuples([index, ], names=(
                                                                    'id_sample', 'id_scan', 'id_position')))#.astype(float)
                    else:
                        self.df_positions.loc[[index], col] = pd.Series([value[id_position]],
                                                                    index=pd.MultiIndex.from_tuples([index, ], names=(
                                                                    'id_sample', 'id_scan', 'id_position')))#.astype(float)

        if which_waxs_xrf == 'xrf':
            self.calculate_xrf_energies()

        self.normalize_signals()

    def load_stored_processed_data(self):
        """
        Example update:
            self=esrf_data.h5Data()
            self.load_stored_processed_data()
            self.add_ec_data()  # or whatever is to be updated
            self.store_processed_data()
        Returns:

        """
        print(f'Load scans and positions data from {self.path_to_pkl_data}')

        def read_csv(path, index_col=None, dtype=None):
            if not path.is_file():
                print(f'Not found {path}')
                return None
            return pd.read_csv(
                path,
                index_col=index_col,
                dtype=dtype
            )
        self.df_scans = read_csv(
            self.path_to_pkl_data / 'df_scans_processed.csv',
            index_col=['id_sample', 'id_scan'],
        ).assign(
            name_scan = lambda df: df['name_scan'].astype(str),  # not float
            t_start__timestamp = lambda df: pd.to_datetime(df['t_start__timestamp']),
            t_end__timestamp = lambda df: pd.to_datetime(df['t_end__timestamp']),
            t_start_abs__min = lambda df: timesync(df, time_col='t_start__timestamp',),
            t_end_abs__min = lambda df: timesync(df, time_col='t_end__timestamp',),
        )

        self.df_positions = read_csv(
            self.path_to_pkl_data / 'df_positions_processed.csv',
            index_col=['id_sample', 'id_scan', 'id_position'],
            #dtype=defaultdict(lambda: np.float64, {'id_sample': str, 'id_scan': int, 'id_position': int, }, )
        ).assign(
            Timestamp = lambda df: pd.to_datetime(df['Timestamp']),
            t_start_scan__timestamp = lambda df: pd.to_datetime(df['t_start_scan__timestamp']),
            t_abs__min = lambda df: timesync(df, time_col='Timestamp', ),
            cell_z_round__mm = lambda df: df.loc[:, 'cell_z__mm'].astype(float).round(3),
        )

        # error that discard values are stored as nan, 0, '0', False, 'False'
        for col in self.df_positions.columns.tolist():
            if col.endswith('_discard'):
                with pd.option_context("future.no_silent_downcasting", True):
                    self.df_positions[col] = self.df_positions[col].replace(
                        to_replace=[np.nan, 'False', '0', 'True', '1'],
                        value=[0, 0, 0, 1, 1],
                    )

        self.df_data_Temp = read_csv(
            self.path_to_pkl_data / 'df_data_Temp_processed.csv',
            index_col=['id_sample', 'electrode', 'id_Temp'],
        )
        self.df_data_Temp['Timestamp'] = pd.to_datetime(self.df_data_Temp['Timestamp'])
        self.df_data_Temp.loc[:, 't_abs__min'] = timesync(self.df_data_Temp, time_col='Timestamp', )

        self.df_gas_events = read_csv(
            self.path_to_pkl_data / 'df_gas_events_processed.csv',
            index_col=['id_sample', 'id_event'],
        )
        self.df_gas_events['Timestamp'] = pd.to_datetime(self.df_gas_events['Timestamp'], format='mixed')
        self.df_gas_events.loc[:, 't_abs__min'] = timesync(self.df_gas_events, time_col='Timestamp', )

        self.ec.exp_ec_batch = read_csv(
            self.path_to_pkl_data / 'ec_exp_ec_batch_processed.csv',
            index_col=['id_sample', 'Nb'],
        )
        self.ec.exp_ec = read_csv(
            self.path_to_pkl_data / 'ec_exp_ec_processed.csv',
            index_col=['id_sample', 'Nb', 'Nl', 'Ne', 'Ns_li', ],
        )
        self.ec.exp_ec['t_start__timestamp'] = pd.to_datetime(self.ec.exp_ec['t_start__timestamp'])
        self.ec.exp_ec.loc[:, 't_abs_start__min'] = timesync(self.ec.exp_ec, time_col='t_start__timestamp', )
        self.ec.exp_ec.assign(t_abs_end__min=lambda df: df.t_abs_start__min.shift(-1))

        self.ec.data_ec = read_csv(
            self.path_to_pkl_data / 'ec_data_ec_processed.csv',
            index_col=['id_sample', 'Nb', 'Nl', 'Ne', 'Ns_li', 'id_data_ec'],
        )
        self.ec.data_ec['Timestamp'] = pd.to_datetime(self.ec.data_ec['Timestamp'], format='mixed')
        self.ec.data_ec.loc[:, 't_abs__min'] = timesync(self.ec.data_ec, time_col='Timestamp', )
        self.ec.data_ec.loc[:, 'j_geo__A_cm2'] = self.ec.data_ec['I/mA'] / 1000 / (np.pi * (0.6/2)**2)

    def store_processed_data(self):
        def store_csv(df, path, name):
            if len(df.index) == 0:
                raise PermissionError(f'Do not store empty DataFrame {name}')
            df.to_csv(path/name)
        print(f'Store scans and positions data in {self.path_to_pkl_data}...')
        store_csv(df=self.df_scans, path=self.path_to_pkl_data, name='df_scans_processed.csv')
        store_csv(df=self.df_positions, path=self.path_to_pkl_data, name='df_positions_processed.csv')
        store_csv(df=self.df_data_Temp, path=self.path_to_pkl_data, name='df_data_Temp_processed.csv')
        store_csv(df=self.df_gas_events, path=self.path_to_pkl_data, name='df_gas_events_processed.csv')
        store_csv(df=self.ec.exp_ec_batch, path=self.path_to_pkl_data, name='ec_exp_ec_batch_processed.csv')
        store_csv(df=self.ec.exp_ec, path=self.path_to_pkl_data, name='ec_exp_ec_processed.csv')
        store_csv(df=self.ec.data_ec, path=self.path_to_pkl_data, name='ec_data_ec_processed.csv')

    def add_sample_data(
            self,
            id_sample: str,
            name_sample_file: Optional[str] = None,
            n_file = None,
            include_name_scan: Optional[list] = None,
            include_name_scan_min: Optional[str] = None,
            include_name_scan_max: Optional[str] = None,
            include_raw_data: bool = False,
            print_choice_origin: bool = False,
            debug: bool = False,
            ignore_warning_param_not_found: bool = False,
            add_environment_data: bool = True,
    ):
        """

        Args:
            id_sample:
            name_sample_file:
            n_file:
            include_name_scan:
            include_name_scan_min:
            include_name_scan_max:
            include_raw_data: add data (xrf spectra, xrd diffractogram) with dimensions==2, more RAM intense
            print_choice_origin:
            debug:

        Returns:

        """
        if name_sample_file is None:
            name_sample_file = self.df_samples.loc[id_sample, 'name_sample']
        print(f'Add files of {name_sample_file} to sample {id_sample} ')

        if n_file is not None:
            warnings.warn('Deprecated. No need as it is stored in sample_origin_position.json')
        n_file = self.df_samples.loc[id_sample, 'n_file']

        # for id_sample in self.samples:
        h5_file_raw = h5py.File(self.get_h5file_path(name_sample_file, n_file, data_type='raw', ), 'r')
        h5_file_processed = h5py.File(self.get_h5file_path(name_sample_file, n_file, data_type='processed', ), 'r')

        # clean any previous input files
        df_input = pd.DataFrame(
            [],
            columns=['name_scan'] + list(self.df_input_params),
            index=pd.MultiIndex(levels=[[], []],
                                codes=[[], []],
                                names=['id_sample', 'id_scan'])
        )

        # loop through all scans of file (raw and processed should have same scans)
        for id_scan, name_scan in enumerate(h5_file_raw.keys()):
            if include_name_scan is not None:
                if name_scan not in include_name_scan:
                    continue
            if include_name_scan_min is not None:
                if int(name_scan.split('.')[0]) < int(include_name_scan_min.split('.')[0]):
                    continue
            if include_name_scan_max is not None:
                if int(name_scan.split('.')[0]) > int(include_name_scan_max.split('.')[0]):
                    continue
            if isinstance(self.df_samples.loc[id_sample, 'name_scan_exclude'], list):
                if name_scan in self.df_samples.loc[id_sample, 'name_scan_exclude']:
                    print(f'Skipped {name_scan} as defined in df_sample.id_scan_exlcude .')
                    continue
            df_input.loc[(id_sample, id_scan), 'name_scan'] = name_scan

            # check whether id_sample in sample param is correct
            _, name_sample_in_file, _ = read_h5param(h5_file_raw,
                                                          name_scan=name_scan,
                                                          path_to_param='sample/name',
                                                          )
            if isinstance(name_sample_in_file, bytes):
                name_sample_in_file = name_sample_in_file.decode('UTF-8')
            if name_sample_file != name_sample_in_file:
                print(
                    f'Wrong metadata name sample in file: filename: {name_sample_file} != param in file: {name_sample_in_file}')

            # read out params
            skipped_cols = []
            for index, h5_param_series in self.h5_data_columns.iterrows():

                # skip raw data
                if not include_raw_data:
                    if '[' in str(h5_param_series.dimension):
                        h5_param_series.dimension = max([val for val in h5_param_series.dimension.strip('[]').split(',')])
                        #print(h5_param_series.dimension)
                    if int(h5_param_series.dimension) > 1:
                        skipped_cols += [h5_param_series.col_name]
                        #print('Skip column', h5_param_series.col_name)
                        continue

                # for h5_file, h5_params in zip([h5_file_raw, h5_file_processed],
                #                              [self.h5_raw_params, self.h5_processed_params]):
                if h5_param_series.h5_file == 'raw':
                    h5_file = h5_file_raw
                elif h5_param_series.h5_file == 'processed':
                    h5_file = h5_file_processed
                else:
                    raise ValueError(f'h5_file_type {h5_param_series.h5_file} not defined')

                param_name, value, unit = read_h5param(h5_file,
                                                            name_scan=name_scan,
                                                            path_to_param=h5_param_series.h5_path,
                                                            ignore_warning_param_not_found=ignore_warning_param_not_found,
                                                            )
                if (param_name != h5_param_series.col_name
                        and h5_param_series.ignore_change_name != 1):
                    print(
                        f'Mismatch of dict keys for {(id_sample, id_scan)}. df_x_params keys {h5_param_series.col_name}, from path_to_param {param_name}')
                # df_scans
                df_input.loc[(id_sample, id_scan), h5_param_series.col_name] = value

        if len(skipped_cols) > 0:
            print(f'Skipped columns {[col for col in skipped_cols]}. Set include_raw_data=True to include')

        # close h5 files
        del h5_file_raw
        del h5_file_processed

        # binary --> str
        for str_param_name in self.h5_data_columns.loc[lambda df: df.dtype.str.contains('b_to_str')].col_name.tolist():
            df_input.loc[:, str_param_name] = df_input.loc[:, str_param_name].str.decode('UTF-8')

        # str --> timestamp
        for timestamp_param_name in self.h5_data_columns.loc[
            lambda df: df.dtype.str.contains('str_to_datetime')
        ].col_name.tolist():
            df_input.loc[
            :,
            timestamp_param_name  # .replace('_str', '')
            ] = pd.to_datetime(df_input.loc[:, timestamp_param_name])

        # additional df_scans columns
        # add name_sample_file and n_file --> one id_sample can have multiple name_sample --> problem with sample/X1
        df_input.loc[:, 'name_sample_file'] = name_sample_file
        df_input.loc[:, 'n_file'] = n_file
        self.df_scans_params += ['name_sample_file', 'n_file']
        self.df_scans_params = list(set(self.df_scans_params))  # addition above leads to duplication

        ## df_input --> df_scans
        self.df_scans = pd.concat(
            [self.df_scans.loc[lambda df: (
                # (df.index.get_level_values('id_sample') != id_sample )
                ~(df.index.isin(df_input.index))
            )],
             df_input.loc[:, self.df_scans_params]
             ],
            axis=0)

        for col in self.df_scans.columns:
            self.df_scans.loc[self.df_scans[col].apply(type) == np.ndarray, col] = np.nan

        ##  df_scans --> update df_sample
        self.update_sample_origin_position(id_sample,
                                           print_choice=print_choice_origin,
                                           )

        ## df_sample --> update df_scans
        self.update_df_scans_from_df_samples(id_sample)

        ## df_input --> df_positions
        def prepare_explode(row):
            """
            Known limitations:
                if 2nd dimension is of same length as first dimension - this will not work!
            """
            # print([v.size if isinstance(v, np.ndarray) else 1 for v in row.values])
            # print(row.index)
            col_lengths = []
            col_lengths2 = []
            for col_name, value in row.items():
                if isinstance(value, np.ndarray):
                    if value.size == 1:
                        # work-around for some values isinstance(value, np.ndarray) although only a float value ...
                        col_lengths += [1]
                        col_lengths2 += [1]
                    else:
                        col_lengths += [value.shape[0]]
                        if len(value.shape) == 1:
                            col_lengths2 += [1]
                        else:
                            col_lengths2 += [value.shape[1]]
                            if len(value.shape) > 2:
                                warnings.warn(f'3D data found in column {col_name} with index {row.name}.')
                else:
                    col_lengths += [1]
                    col_lengths2 += [1]
            # col_lengths = [v.shape[0] if isinstance(v, np.ndarray) else 1 for v in row.values]
            # print(row.name, col_lengths, col_lengths2)
            col_lengths_unique = list(set(col_lengths))
            col_length_max = max(col_lengths_unique)

            if col_length_max in col_lengths2:
                col_lengths_unique = set(col_lengths)
                col_lengths_unique.remove(
                    col_length_max)  # do no consider wrong 2nd dimension when trying to get 1st dimension length
                # if 2nd dimension is of same length as first dimension - this will not work!
                # alternative: assuming most columns have 1st dimension length --> col_length_max coul dbe arrived fro occurence in col_lengths
                # print(row.name, col_lengths_unique, col_lengths)
                if len(list(col_lengths_unique)) > 0:
                    col_length_max = max(list(col_lengths_unique))
                else:
                    print(f'2nd dimension length of 1 only for {row.name}')

            if col_length_max - 1 in col_lengths_unique:
                row.loc['last_scan_half_removed'] = True
                col_length_full_scan = col_length_max - 1
                print(f'Last scan incomplete with idx {row.name} due to {row.end_reason}, '
                      f'incomplete scan is removed with detected col_lengths: {col_lengths}')
            else:
                row.loc['last_scan_half_removed'] = False
                col_length_full_scan = col_length_max
            row.loc['count_datapoints'] = col_length_full_scan
            row.loc['id_position'] = list(range(col_length_full_scan))

            # return row
            additional_id_columns = {'fx_det0': 'id_xrf',
                                     'q__A^-1': 'id_waxs', }
            for col_length, col_length2, (col_name, value) in zip(col_lengths, col_lengths2, row.items()):

                if col_length == 1:
                    # columns which has not been changed during scan --> extend to prepare explode
                    row.loc[col_name] = np.full(shape=col_length_full_scan, fill_value=value)
                elif col_length == col_length_full_scan + 1:
                    row.loc[col_name] = value[:-1]
                elif col_length != col_length_full_scan:
                    if col_length in col_lengths2:
                        # 1D data for 2nd dimension of other column but equal for 1st dimension
                        row.loc[col_name] = np.full(shape=(col_length_full_scan,) + value.shape,
                                                    # 3D or higher dimension would be supported
                                                    fill_value=value)
                        # so far only known for q__A^-1 throw warning for others
                        if col_name not in ['q__A^-1']:
                            warnings.warn(f'Extended data array of column {col_name} along scan dimension.')
                    else:
                        # print(col_length == 1,
                        #      col_length == col_length_full_scan+1,
                        #      col_length != col_length_full_scan,
                        #      '   ', col_length in col_lengths2, col_length, col_lengths2, col_length_full_scan)
                        raise ValueError(
                            f'Cannot prepare column {col_name} for df_positions preparation with index: {row.name} and col_lengths={col_lengths}')

                # special for xrf data - no x_column found yet
                if col_name in additional_id_columns.keys():
                    id_col_name = additional_id_columns[col_name]
                    value_edited = row.loc[col_name]
                    if isinstance(value_edited, np.ndarray):
                        # print(value_edited)
                        if not np.isnan(value_edited).all():
                            row.loc[id_col_name] = np.full_like(value_edited, np.arange(value_edited.shape[1]))
                        else:
                            # print(value_edited)
                            row.loc[id_col_name] = value_edited  # np.nan
                            #warnings.warn(f'{id_col_name} not created for {row.name} with all-nan value ' +
                            #              str(value_edited)[:10])

                    else:
                        warnings.warn(f'{id_col_name}not created for {row.name} with not array value {value_edited}')

            return row

        if debug:
            self.df_input = df_input

        df_input_explode_prepare_params = self.df_positions_params  # + self.df_xrf_params + self.df_waxs_integrated_params
        df_input_explode_prepare = df_input.loc[:, df_input_explode_prepare_params+['end_reason']]  # end_reason for error message
        df_input_explode_prepare = df_input_explode_prepare.apply(lambda row: prepare_explode(row), axis=1)\
            .drop(columns=['end_reason'])


        scan_cols = ['count_datapoints', 'last_scan_half_removed']
        positions_cols = [col for col in df_input_explode_prepare.columns if col not in scan_cols]
        if scan_cols[0] not in self.df_scans.columns:
            self.df_scans = self.df_scans.join(df_input_explode_prepare[scan_cols])
        if debug:
            self.df_input_explode_prepare = df_input_explode_prepare
        df_input_explode = df_input_explode_prepare[positions_cols].explode(column=positions_cols,
                                                                            ignore_index=False).set_index(
            'id_position', append=True).sort_index()

        for float_col in self.h5_data_columns.loc[lambda df: (
                (df.dtype == 'float')
                & (df.col_df_positions == 1)
        )].col_name.tolist():
            df_input_explode.loc[:, float_col] = df_input_explode[float_col].astype(np.float64)

        # transfer Timestamp do df_positions
        df_input_explode = df_input_explode.join(
            pd.to_datetime(self.df_scans.t_start__timestamp).rename('t_start_scan__timestamp'),
            on=['id_sample', 'id_scan']).assign(
            Timestamp=lambda df: df.t_start_scan__timestamp + pd.to_timedelta(df.t__s, unit='s'))

        self.df_positions = pd.concat(
            [self.df_positions.loc[
                 lambda df: ~df.index.isin(df_input_explode.index)
                #df.index.get_level_values('id_sample') != id_sample
             ],
             df_input_explode  # .loc[:, self.df_positions_params] # all columns as long as no df_xrf, df_waxs
             ])

        if include_raw_data:
            self.calculate_xrf_energies()

        # normalization
        self.normalize_signals()

        # get cell_coordinates
        self.calculate_cell_coordinates(id_sample=id_sample)

        # get id_position_y/z for meshes
        self.get_mesh_id_position_y_z()

        # add environment data
        if add_environment_data:
            self.add_Temp_data(id_sample=id_sample)
            self.add_Gas_data(id_sample=id_sample)
            self.add_ec_data(id_sample=id_sample)

    def to_pickle(self):
        # problem csv doesnt stor array in cell values properly
        for id_sample, row in self.df_samples.iterrows():
            for df, df_name in zip([self.df_scans,
                                    # self.df_positions
                                    ],
                                   ['df_scans',
                                    # 'df_positions'  # not for df_positions disk space+ speed
                                    ]):
                if id_sample in df.index.get_level_values('id_sample'):
                    pkl_name = str(id_sample) + '_' + df_name + '.pkl'
                    pkl_file_path = self.path_to_pkl_data / pkl_name
                    if pkl_file_path.exists():
                        print(f'Overwrite {pkl_name} ...')
                    df.loc[lambda dfx: dfx.index.get_level_values('id_sample') == id_sample,  # keep id_sample col
                    :].to_pickle(pkl_file_path)
                    print(f'Saved {pkl_name}')
            # if id_sample in self.df_positions.index.get_level_values('id_sample'):
            #    self.df_positions.loc[id_sample, :].to_csv(self.path_to_pkl_data / (str(id_sample) + '_df_positions.csv'))

    def read_pickle(self, id_samples=None):
        if id_samples is None:
            id_samples = self.df_samples.index.tolist()
        for pkl_file_path in self.path_to_pkl_data.glob('*.pkl'):
            pkl_name = pkl_file_path.name
            id_sample_pkl = pkl_name.split('_df_')[0]
            df_name = 'df_' + pkl_name.split('_df_')[1].replace('.pkl', '')
            if str(id_sample_pkl) in str(id_samples):
                id_sample = id_sample_pkl
                if df_name == 'df_scans':
                    self.df_scans = pd.concat([
                        self.df_scans.loc[lambda df: df.index.get_level_values('id_sample') != id_sample],
                        pd.read_pickle(
                            pkl_file_path,
                            # index_col=['id_sample', 'id_scan']
                        )
                    ])
                elif df_name == 'df_positions':
                    self.df_positions = pd.concat([
                        self.df_positions.loc[lambda df: df.index.get_level_values('id_sample') != id_sample],
                        pd.read_pickle(
                            pkl_file_path,
                            # index_col=['id_sample', 'id_scan', 'id_position']
                        )
                    ])
                else:
                    raise FileExistsError(f'Cannot handle found pkl file: {pkl_name}')
                print(f'Read {pkl_name} and append to self.{df_name}')

        # requires df_positions
        # for id_sample in id_samples:  # extra loop - so that all dfs per sample are intiialized
        #    self.calculate_cell_coordinates(id_sample=id_sample)
        # self.normalize_signals()

    def calculate_xrf_energies(self):
        self.df_positions.loc[:, 'E_xrf__keV'] = (self.df_positions.id_xrf + 1) * 0.02  # assuming 0-indexing
        print('E_xrf__keV is now available in df_positions')

    def normalize_signals(
            self,
            col_scale='scaled_mondio'
    ):
        # Normalization for WAXS intensity was already performed within ID31 WAXS processing tool
        if (self.df_positions.scaled_mondio == 0).any():
            warnings.warn(f'col_scale={col_scale} == 0 '
                          f'for {self.df_positions.loc[ lambda df: df.scaled_mondio == 0].index} set to nan' )
            self.df_positions.loc[lambda df: df.scaled_mondio == 0] = np.nan
        for norm_param in self.norm_params:
            self.df_positions.loc[:, norm_param + '_norm'] \
                = self.df_positions[norm_param] / self.df_positions[col_scale]

    def calculate_cell_coordinates(
            self,
            id_sample=None,
            ignore_motors=None,
    ):
        """
        Adds cell_y__mm and cell_z__mm to self.df_positions
        """
        if id_sample is None:
            id_samples = self.df_scans.index.get_level_values('id_sample')
        else:
            id_samples = [id_sample]

        for id_sample in id_samples:
            print('calculate_cell_coordinates for ', id_sample, 'from', id_samples)
            ignore_motors_df_samples = self.df_samples.loc[id_sample, 'cell_alignment_ignore_motors']
            if ignore_motors is None:
                ignore_motors = ignore_motors_df_samples
            else:
                if np.isnan(ignore_motors_df_samples):
                    warnings.warn('ignore_motors from df_samples is overwritten - cell might not be aligned')
                elif list(ignore_motors) != list(ignore_motors_df_samples):
                    warnings.warn('ignore_motors from df_samples is overwritten - cell might not be aligned')
                else:
                    raise ValueError('ignore_motors is deprecated and append to df_samples')
            if not isinstance(ignore_motors, list):
                if not np.isnan(ignore_motors):
                    print(f'Can\'t read ignore_motors {ignore_motors}')
                ignore_motors = []
            # cell_y < 0 left of cell
            # ny < 0 left of cell
            # sampy < 0 right of cell
            cell_y_to_ny = 1
            cell_y_to_sampy = -1

            # cell_z < 0 bottom of cell
            # h1tz__mm < 0 top of cell
            # fzh__mm < 0 ? of cell
            cell_z_to_h1tz = -1
            # cell_z_to_fzh = -1

            motors_aligned = ['nth', 'nai', 'h1ry__deg']

            select_aligned_scans = (self.df_scans.index.get_level_values('id_sample') == id_sample)
            for motor in motors_aligned:
                if motor not in ignore_motors:
                    select_aligned_scans = (
                            select_aligned_scans
                            & (self.df_scans[motor] == self.df_samples.loc[id_sample, motor + '_0'])
                    )
            add_remark_to_col_name = ''
            if len(ignore_motors) > 0:
                add_remark_to_col_name += '_ignore_' + '_'.join(ignore_motors)
            col_name_cell_aligned = 'cell_aligned' + add_remark_to_col_name

            self.df_scans.loc[select_aligned_scans, col_name_cell_aligned] = True
            """
            # old version without motor skippable
            self.df_scans.loc[lambda dfsc: (
                    (dfsc.index.get_level_values('id_sample') == id_sample)
                    & (dfsc.nth == self.df_samples.loc[id_sample, 'nth_0'])
                    & (dfsc.nai == self.df_samples.loc[id_sample, 'nai_0'])
                    & (dfsc.h1ry__deg == self.df_samples.loc[id_sample, 'h1ry__deg_0'])
            ), 'cell_aligned'] = True
            """

            selection_aligned = (
                    (self.df_positions.index.get_level_values('id_sample') == id_sample)
                    & (self.df_positions.index.get_level_values('id_scan').isin(
                self.df_scans.loc[lambda dfsc: dfsc[col_name_cell_aligned] == True, :].index.get_level_values(
                    'id_scan'))
                    )
            )

            selection_aligned_z = (
                    (self.df_positions.index.get_level_values('id_sample') == id_sample)
                    & (self.df_positions.index.get_level_values('id_scan').isin(
                self.df_scans.loc[lambda dfsc: dfsc[col_name_cell_aligned] == True, :].index.get_level_values(
                    'id_scan'))
                    )
                    & (self.df_positions.fzh__mm == self.df_samples.loc[id_sample, 'fzh__mm_0'])
            )

            self.df_positions.loc[selection_aligned, 'cell_y__mm' + add_remark_to_col_name] \
                = (cell_y_to_ny * (
                    self.df_positions.loc[selection_aligned, 'ny__mm'] - self.df_samples.loc[id_sample, 'ny__mm_0'])
                   + cell_y_to_sampy * (
                           self.df_positions.loc[selection_aligned, 'sampy__mm'] - self.df_samples.loc[
                       id_sample, 'sampy__mm_0'])
                   )
            self.df_positions.loc[selection_aligned_z, 'cell_z__mm' + add_remark_to_col_name] \
                = (cell_z_to_h1tz * (
                    self.df_positions.loc[selection_aligned_z, 'h1tz__mm'] - self.df_samples.loc[
                id_sample, 'h1tz__mm_0'])
                   # + cell_z_to_fzh * (self.df_positions.loc[selection_aligned_z, 'fzh__mm'] - self.df_samples.loc[id_sample, 'fzh__mm_0'])
                   )

        # transfer cell_y__mm from df_positions to df_scans if not changed
        col_transfer_positions_scans = ['cell_y__mm', 'cell_z__mm']
        if any([col not in self.df_positions.columns for col in col_transfer_positions_scans]):
            warnings.warn(f'Columns {col_transfer_positions_scans} not found in df_positions. '
                          f'Skipped calculation of land_channel position')
        else:
            for col in col_transfer_positions_scans:
                if col in self.df_scans.columns:
                    self.df_scans = self.df_scans.drop(columns=[col])
                self.df_scans = self.df_scans.join(
                    self.df_positions
                        .groupby(['id_sample', 'id_scan'])[col]
                        .agg(['first', 'nunique'])
                        .loc[lambda df: df['nunique'] == 1, 'first']
                        .rename(col)
                )
            self.df_scans['land_channel'] = pd.cut(self.df_scans.cell_y__mm,
                                                   bins=analysis_parameters.dict_land_channel['bins'],
                                                   labels=analysis_parameters.dict_land_channel['labels'])
            self.df_positions['land_channel'] = pd.cut(self.df_positions.cell_y__mm,
                                                   bins=analysis_parameters.dict_land_channel['bins'],
                                                   labels=analysis_parameters.dict_land_channel['labels'])

            print(
                f'cell_y__mm{add_remark_to_col_name}, cell_z__mm{add_remark_to_col_name} '
                f'are now available in df_positions and df_scans')

    def get_mesh_id_position_y_z(self):
        for index, row in self.df_scans.iterrows():
            if 'amesh' in row.title:
                id_sample, id_scan = index
                selector_position = ((self.df_positions.index.get_level_values('id_sample') == id_sample)
                                     & (self.df_positions.index.get_level_values('id_scan') == id_scan))
                selector_scan = ((self.df_scans.index.get_level_values('id_sample') == id_sample)
                                 & (self.df_scans.index.get_level_values('id_scan') == id_scan))

                self.df_positions.loc[selector_position, 'cell_y_round__mm'] \
                    = self.df_positions.loc[selector_position, 'cell_y__mm'].astype(float).round(3)
                self.df_positions.loc[selector_position, 'cell_z_round__mm'] \
                    = self.df_positions.loc[selector_position, 'cell_z__mm'].astype(float).round(3)

                if len(self.df_positions.loc[selector_position].groupby('cell_y_round__mm').t__s.count().unique()) > 1:
                    warnings.warn(f'Failed defintion of id_position_y for {id_sample, id_scan}')
                if len(self.df_positions.loc[selector_position].groupby('cell_z_round__mm').t__s.count().unique()) > 1:
                    warnings.warn(f'Failed defintion of id_position_z{id_sample, id_scan}')

                self.df_positions.loc[selector_position, 'id_position_y'] = np.nan
                self.df_positions.loc[selector_position, 'id_position_z'] = np.nan

                df_positions_sorted = self.df_positions.loc[selector_position].sort_values(
                    ['cell_z_round__mm', 'cell_y_round__mm'],
                    ascending=[False, True],  # origin: highest z, lowest y
                )
                self.df_positions.loc[selector_position, 'id_position_y'] = \
                    df_positions_sorted.groupby('cell_z_round__mm').cell_z_round__mm.rank('first').astype(int) - 1
                self.df_positions.loc[selector_position, 'id_position_z'] = \
                    df_positions_sorted.groupby('cell_y_round__mm').cell_y_round__mm.rank('first').astype(int) - 1
            #else:
            #    print('id_position_y, id_position_z not calculated: Not an amesh: ', row.title)
        if 'id_position_y' in self.df_positions.columns:
            print('id_position_y, id_position_z, cell_y_round__mm, cell_z_round__mm are now available in df_positions')

    def name_scan_to_id_scan(self, id_sample, name_scan):
        id_scan = self.df_scans.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.name_scan == name_scan))].index.get_level_values('id_scan')[0]
        return id_scan

    def selector_df_positions(
            self,
            id_sample: Optional[str] = None,
            id_scan: Optional[int] = None,
            id_position: Optional[int] = None,
            selector: Optional[None] = None,
    ):
        if selector is not None:
            if id_sample is not None or id_scan is not None or id_position is not None:
                raise ValueError('Give either selector or id_sample/id_scan/id_position not both')
            return selector
        elif id_sample is not None and id_scan is not None and id_position is not None:
            return (
                    (self.df_positions.index.get_level_values('id_sample') == id_sample)
                    & (self.df_positions.index.get_level_values('id_scan') == id_scan)
                    & (self.df_positions.index.get_level_values('id_position') == id_position)
            )
        elif id_sample is not None and id_scan is not None:
            return (
                    (self.df_positions.index.get_level_values('id_sample') == id_sample)
                    & (self.df_positions.index.get_level_values('id_scan') == id_scan)
            )
        elif id_sample is not None:
            return self.df_positions.index.get_level_values('id_sample') == id_sample
        elif id_scan is not None:
            return self.df_positions.index.get_level_values('id_scan') == id_scan
        else:
            return slice(None)

    def selector_df_scans(
            self,
            id_sample: str,
            id_scan: int
    ):
        return ((self.df_scans.index.get_level_values('id_sample') == id_sample)
                & (self.df_scans.index.get_level_values('id_scan') == id_scan))

    def selector_sample_scan_positions(
            self,
            sample_scan_positions: dict,
    ):
        selectors_df_position = []
        for id_sample, scan_positions in sample_scan_positions.items():
            for name_scan, arr_id_positions in scan_positions.items():
                id_scan = self.name_scan_to_id_scan(id_sample, name_scan)
                selectors_df_position += [(
                        (self.df_positions.index.get_level_values('id_sample') == id_sample)
                        & (self.df_positions.index.get_level_values('id_scan') == id_scan)
                        & (self.df_positions.index.get_level_values('id_position').isin(arr_id_positions))
                )]

        return np.logical_or.reduce(np.array(selectors_df_position))

    def df_scans_positions_for_mesh(
            self,
            id_sample: str,
            id_scan: int
    ):
        # motor_y = self.df_samples.loc[id_sample, 'motor_y']  # motor position seems not necessary rather cell coordinates
        # motor_z = self.df_samples.loc[id_sample, 'motor_z']
        selector_position = self.selector_df_positions(id_sample, id_scan)
        selector_scan = self.selector_df_scans(id_sample, id_scan)

        self.df_positions.loc[selector_position, 'cell_y_round__mm'] \
            = self.df_positions.loc[selector_position, 'cell_y__mm'].astype(float).round(3)
        self.df_positions.loc[selector_position, 'cell_z_round__mm'] \
            = self.df_positions.loc[selector_position, 'cell_z__mm'].astype(float).round(3)

        if len(self.df_positions.loc[selector_position].groupby('cell_y_round__mm').t__s.count().unique()) > 1:
            raise ValueError('Failed defintion of id_position_y')
        if len(self.df_positions.loc[selector_position].groupby('cell_z_round__mm').t__s.count().unique()) > 1:
            raise ValueError('Failed defintion of id_position_z')

        self.df_positions.loc[:, 'id_position_y'] = np.nan
        self.df_positions.loc[:, 'id_position_z'] = np.nan

        df_positions_sorted = self.df_positions.loc[selector_position].sort_values(
            ['cell_z_round__mm', 'cell_y_round__mm'],
            ascending=[False, True],  # origin: highest z, lowest y
        )
        self.df_positions.loc[selector_position, 'id_position_y'] = \
            df_positions_sorted.groupby('cell_z_round__mm').cell_z_round__mm.rank('first').astype(int) - 1
        self.df_positions.loc[selector_position, 'id_position_z'] = \
            df_positions_sorted.groupby('cell_y_round__mm').cell_y_round__mm.rank('first').astype(int) - 1

        df_scans_z = self.df_scans.loc[selector_scan].join(
            self.df_positions.loc[selector_position]
                .groupby(['id_sample', 'id_scan', 'id_position_y']).id_position_y
                .count().rename('id_position_z_max').reset_index().set_index(['id_sample', 'id_scan']),
            on=['id_sample', 'id_scan']
        ).set_index('id_position_y', append=True)

        df_scans_y = self.df_scans.loc[selector_scan].join(
            self.df_positions.loc[selector_position]
                .groupby(['id_sample', 'id_scan', 'id_position_z']).id_position_z
                .count().rename('id_position_y_max')
                .reset_index().set_index(['id_sample', 'id_scan']),
            on=['id_sample', 'id_scan']
        ).set_index('id_position_z', append=True)

        df_positions_z = self.df_positions.loc[selector_position].reset_index().set_index(
            ['id_sample', 'id_scan', 'id_position_y', 'id_position_z']).sort_index()
        df_positions_y = self.df_positions.loc[selector_position].reset_index().set_index(
            ['id_sample', 'id_scan', 'id_position_z', 'id_position_y']).sort_index()

        return df_scans_y, df_scans_z, df_positions_y, df_positions_z

    def get_df_positions_main_material(
            self,
            scene,
            df_positions_selector=None,
            cell_y__mm='cell_y__mm',
            cell_z__mm='cell_z__mm',
    ):
        if df_positions_selector is None:
            df_positions_selector = slice(None)
        self.df_positions.loc[df_positions_selector, 'main_material'] \
            = self.df_positions.loc[df_positions_selector].apply(
            lambda row: cell_beam_crossing.get_main_material(
                cell_y__mm=row[cell_y__mm],
                cell_z__mm=row[cell_z__mm],
                scene=scene,
                #material_color_map=material_color_map,
            ),
            axis=1)

    def integrate_waxs_peaks(
            self,
            **kwargs,
    ):
        """ # change method by input, removed - instead change analysis_parameters.py
        if methods is None:
            methods = get_default_dict(
                dict_default=analysis_parameters.dict_waxs_peak_integration,
                dict_user=methods)
        """
        print('Integrating WAXS peaks...')
        self.integrate_peaks(
            x_col='q__A^-1',
            y_col='intensity',
            methods=analysis_parameters.dict_waxs_peak_integration,
            h5_group_name='p3_peaks_integrate',
            which_waxs_xrf='waxs',
            **kwargs,
        )

    def integrate_xrf_peaks(
            self,
            **kwargs,
    ):
        print('Integrating XRF peaks...')
        if 'E_xrf__keV' not in self.df_positions.columns:
            self.calculate_xrf_energies()

        self.integrate_peaks(
            x_col='E_xrf__keV',
            y_col='fx_det0_norm',
            methods=analysis_parameters.dict_xrf_peak_integration,
            h5_group_name='fx_det0_peaks_integrate',
            which_waxs_xrf='xrf',
            **kwargs,
        )

    def integrate_peaks(
            self,
            x_col: str,
            y_col: str,
            methods: dict,
            h5_group_name: str,
            which_waxs_xrf: str,
            id_sample: Optional[str] = None,
            id_scan: Optional[int] = None,
            id_position: Optional[int] = None,
            selector: Optional[None] = None,
            display_result: bool = False,
            display_result_name_peak: Optional[str] = None,
            ax_display: Optional[matplotlib.axes.Axes]=None,
            print_discard_message: bool = False,
            store_results_to_h5: bool = True,
            load_missing_raw_data: bool = False,

    ):
        if store_results_to_h5 and (id_sample is not None or id_scan is not None or selector is not None):
            raise ValueError('store_results_to_h5 not with given id_sample, id_scan, selector')
        selector = self.selector_df_positions(
            id_sample=id_sample, id_scan=id_scan, id_position=id_position, selector=selector
        )

        if not load_missing_raw_data:
            for col in [x_col, y_col]:
                if col not in self.df_positions.columns:
                    raise ValueError(f'{col} not contained in self.df_positions, load_raw_data only for single scan')
                if self.df_positions.loc[selector, col].isna().all():
                    raise ValueError(f'{col} in self.df_positions only NaNs, load_raw_data only for single scan')
        else:
            need_load_raw_data = False
            if y_col not in self.df_positions.columns:
                need_load_raw_data = True
                id_position = self.df_positions.loc[selector].index.get_level_values('id_position')
            #elif self.df_positions.loc[selector, y_col].isna().all():
            #    need_load_raw_data = True
            #    id_position = None
            # covered by any
            elif self.df_positions.loc[selector, y_col].isna().any():
                need_load_raw_data = True
                id_position = self.df_positions.loc[selector]\
                                               .loc[lambda df: df[y_col].isna()]\
                                               .index.get_level_values('id_position')
                #print(id_position)
                #else:
                #   # id_position already defined? will not be defined a second time
            if need_load_raw_data:
                df_positions_selected_load = self.df_positions.loc[selector]\
                    .loc[lambda df: df.index.get_level_values('id_position').isin(id_position)]
                id_sample_selected = df_positions_selected_load.index.get_level_values('id_sample').unique()
                id_scan_selected = df_positions_selected_load.index.get_level_values('id_scan').unique()
                if len(id_sample_selected) > 1 or len(id_scan_selected) > 1:
                    raise NotImplementedError('load_raw_data only developed for single id_sample and id_scan.')

                self.load_raw_data(
                    id_sample=id_sample_selected[0],
                    id_scan=id_scan_selected[0],
                    id_position=id_position,  # None = all
                    which_waxs_xrf=which_waxs_xrf,
                )


        old_columns = self.df_positions.columns

        df_positions_new = self.df_positions.loc[selector]\
            .apply(
                lambda row: apply_integrate_peaks(
                    row,
                    x_col=x_col,
                    y_col=y_col,
                    methods=methods,
                    display_result=display_result,
                    display_result_name_peak=display_result_name_peak,
                    ax_display=ax_display,
                    print_discard_message=print_discard_message,
                    df_scan=self.df_scans.loc[self.selector_df_scans(
                        id_sample=row.name[0],
                        id_scan=row.name[1]
                    )],
                ), axis=1)
        new_columns = [col for col in self.df_positions.columns if col not in old_columns]
        df_positions_other = self.df_positions.loc[lambda df: ~df.index.isin(df.loc[selector].index)]
        if len(df_positions_other.index) > 0:
            self.df_positions = pd.concat([
                df_positions_other,
                df_positions_new
            ]).sort_index()
        else:
            self.df_positions = df_positions_new.copy()
        print(', '.join(new_columns), ' are now available in df_positions') if len(new_columns) > 0 else ''

        # add to h5
        if store_results_to_h5:  # init file
            def write_h5_value(h5obj, name, data, dtype_str=False):
                if name in h5obj:
                    del h5obj[name]

                if isinstance(data, dict):
                    # Create group for the dictionary
                    subgroup = h5obj.create_group(name)
                    for subkey, subvalue in data.items():
                        # Recursively write subitems
                        write_h5_value(subgroup, subkey, subvalue)
                elif isinstance(data, str) or dtype_str:
                    h5obj.create_dataset(name, data=data, dtype=h5py.string_dtype(encoding='utf-8'))
                else:
                    h5obj.create_dataset(name, data=data)

            integrate_columns = [col for col in self.df_positions.columns if
                                 col.startswith(get_integrate_col_name(y_col, return_base_only=True))]

            print(f'Store integrated data in processed file in group: {h5_group_name}')

            for integrate_col in integrate_columns:
                if not integrate_col in self.h5_data_columns.col_name.values:
                    print(f'{integrate_col} not yet added to path_to_h5_data_columns_xlsx')

            if not h5_group_name in ['p3_peaks_integrate', 'fx_det0_peaks_integrate']:
                raise ValueError('Safe stop, deleting of groups only enabled for '
                                 '"p3_peaks_integrate", "fx_det0_peaks_integrate"'
                                 f'not for {h5_group_name}.')

            for index, row in self.df_scans.iterrows():
                h5_file_path = self.get_h5file_path(
                    name_sample_file=row.name_sample_file,
                    n_file=row.n_file,
                    data_type='processed',
                    # print_path=True,
                )
                #print(f'Store integrated data for {index} to {h5_file_path} : {h5_group_name}')
                #h5_file_processed = h5py.File(h5_file_path, 'r+')
                with h5py.File(h5_file_path, 'r+') as h5_file_processed:
                    h5_file_scan_selected = h5_file_processed[row.name_scan]
                    if 'h5_group_name' in h5_file_scan_selected.keys():
                        del h5_file_scan_selected[h5_group_name]  # remove group in case columns are renamed
                    h5_name_scan_p3_peaks_integrate = h5_file_scan_selected.require_group(h5_group_name)

                    for integrate_col in integrate_columns:
                        # display(self.df_positions.loc[index, integrate_col].values)
                        data = self.df_positions.loc[index, integrate_col].values
                        #display(self.df_positions.loc[index, integrate_col])
                        if self.df_positions.loc[index, integrate_col].isna().all():
                            warnings.warn(f'Only NaN found for {index}/{integrate_col}. Skipped and not stored.')
                            continue
                        if self.df_positions.loc[index, integrate_col].dtype == 'O':
                            # Object dtype not supported by h5
                            # this can happen to integrate_xxx_discard with True/False/NaN entries
                            data_pre = self.df_positions.loc[index, integrate_col]
                            if 'discard' in integrate_col and data_pre.isna().any():
                                data_pre.loc[lambda series: series.isna()] = False

                            col_dtype = self.h5_data_columns.loc[lambda df: df.col_name == integrate_col].dtype.iloc[0]
                            data = data_pre.astype(
                                col_dtype  # works also with str from excel
                            ).values



                        write_h5_value(
                            h5obj=h5_name_scan_p3_peaks_integrate,
                            name=integrate_col,
                            data=data,
                        )
                    write_h5_value(
                        h5obj=h5_name_scan_p3_peaks_integrate,
                        name='methods',
                        data=methods,
                    )

                    #h5_file_processed.close()
                    #del h5_file_processed  # closing

    def define_components(self, include=None):
        self.df_positions = analysis_parameters.define_components(self.df_positions, include=include)

    def integrate_along_z(
            self,
            id_sample,
            id_scans,
            cell_y__mm,
            waxs_name_peaks: Optional[list] = None,
            xrf_name_peaks: Optional[list] = None,
            xrf_waxs_cols_integrate: Optional[list] = None,
            linescans_amesh_cell_y__mm_linking_round: int = 1,
            cell_z_integrate_lims: Optional[list] = None, #analysis_parameters.cell_z_integrate_lims,
            cell_z_integrate_lims_label: Optional[list] = None, #analysis_parameters.cell_z_integrate_lims,
            cols_agg_first=None,
            include_end_reason=None,
            integrate_data_selectors: Optional[dict] = None,
    ):
        """
        Returns result in new dataframe (storing df_scans not handled reurn yet)
        cell_z_integrate_lims/cell_z_integrate_lims_label, integrate_data_selectors have similar functionality do not use bth at the same time

        """
        if (cell_z_integrate_lims is not None or cell_z_integrate_lims_label is not None) and integrate_data_selectors is not None:
            if any([abs(item) != np.infty for item in sum(cell_z_integrate_lims, [])]):
                print(cell_z_integrate_lims, integrate_data_selectors)
                raise ValueError('Ue only one cell_z_integrate_lims or integrate_data_selectors. Using both calcualtes all integrate_data_selectors in all cell_z_integrate_lims.')
        if integrate_data_selectors is None:
            integrate_data_selectors = ['all']
        else:
            if any([col not in self.df_positions.columns for col in integrate_data_selectors]):
                self.define_components()
        if cols_agg_first is None:
            cols_agg_first = ['id_position_y', 'cell_y__mm', 'cell_y_round__mm', 'land_channel', ]
        if isinstance(id_scans, int):
            id_scans = [id_scans]
        if isinstance(cell_y__mm, float):
            if np.isnan(cell_y__mm):
                raise ValueError('cell_y__mm cant be nan')
            cell_y_round__mm_float = np.round(cell_y__mm, linescans_amesh_cell_y__mm_linking_round)
        elif isinstance(cell_y__mm, list) or isinstance(cell_y__mm, np.ndarray):
            cell_y_round__mm_float = np.round(cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round)
        else:
            cell_y_round__mm_float = cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round)
        #print(cell_y_round__mm_float)

        if xrf_waxs_cols_integrate is None:
            if waxs_name_peaks is None:
                waxs_name_peaks = ['intensity_integrate_' + name_peak_base for name_peak_base in
                                   analysis_parameters.dict_waxs_peak_integration.keys()]
            if xrf_name_peaks is None:
                xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak_base for name_peak_base in
                                  analysis_parameters.dict_xrf_peak_integration.keys()]
            xrf_waxs_cols_integrate = [*xrf_name_peaks, *waxs_name_peaks]

        from rottcher_tracing.plotting import plot_templates
        cell_z_integrate_lims = plot_templates.allow_multiple_cell_z_integrate_lims(
            cell_z_integrate_lims=cell_z_integrate_lims,
            cell_z_integrate_lims_label=cell_z_integrate_lims_label,
            len_name_peaks=len(xrf_waxs_cols_integrate),
            id_sample=id_sample,
        )
        if cell_z_integrate_lims_label is None:
            cell_z_integrate_lims_label = [None]*len(xrf_waxs_cols_integrate)
        if len(cell_z_integrate_lims_label) != len(xrf_waxs_cols_integrate):
            raise ValueError('cell_z_integrate_lims_label and xrf_waxs_cols_integrate must be list of same length')

        def apply_integrate_z(group, cols_integrate, cell_z_integrate_lims, cell_z_integrate_lims_label, multiple_cell_z_lims):
            # display(group.cell_z__mm)
            x_col = 'cell_z__mm'
            x = group[x_col]

            group_agg = {}
            for col, cell_z_integrate_lim, cell_z_integrate_lim_label in zip(cols_integrate, cell_z_integrate_lims, cell_z_integrate_lims_label):  # group.columns if col !=x_col]:
                col_discard = col + '_discard'
                for integrate_data_selector in integrate_data_selectors:
                    selector = group.assign(all_true=True).all_true #slice(None)
                    # always unselect discarded if col available
                    if col_discard in group.columns:
                        if group[col_discard].any():
                            selector = group[col_discard] != True
                            #print(selector)
                            # print(f'{group.index[0][:2]} discarded {group[col_discard].sum()} points for linescan integration for {col}')

                    # additional selector
                    if integrate_data_selector != 'all':
                        selector = ((selector) & (group[integrate_data_selector]))

                    # additional selector for cell_z_lims
                    if multiple_cell_z_lims:
                        selector = (
                                (selector)
                                & (group.cell_z_round__mm >= min(cell_z_integrate_lim))
                                & (group.cell_z_round__mm <= max(cell_z_integrate_lim))
                        )
                    #print(integrate_data_selector, cell_z_integrate_lim_label, cell_z_integrate_lim, sum(selector))
                    # always remove intensities < 0
                    #selector = ((selector) & (group[col] > 0))
                    group.loc[group[col]<0, col] = 0

                    group_agg[col + '_integrate_z_discarded'] = (group[col_discard] == True).astype(int).sum()

                    new_col_base = col + \
                                   ('_' + integrate_data_selector if integrate_data_selector != 'all' else '')+ \
                                   ('_' + cell_z_integrate_lim_label if cell_z_integrate_lim_label is not None else '')
                    #print(new_col_base, type(new_col_base))
                    if len(group.loc[selector, col].dropna().index) == 0:
                        group_agg[new_col_base + '_integrate_z'] = np.nan
                        group_agg[new_col_base + '_max'] = np.nan
                        group_agg[new_col_base + '_count'] = np.nan
                        group_agg[f'cell_z__mm_at_{col}_max'] = np.nan
                        group_agg[f'{new_col_base}_zlim_max'] = np.nan
                        group_agg[f'{new_col_base}_zlim_min'] = np.nan
                        continue

                    group_agg[new_col_base + '_integrate_z'] = (-1) * scipy.integrate.simpson(
                        group.loc[selector, col],
                        x=x.loc[selector]
                    )
                    if group_agg[new_col_base + '_integrate_z'] < 0:
                        print(f'Integrated value < 0 for {new_col_base}_integrate_z', group.id_position_y[0])
                    # not that efficient aggregation algorithm but how else using selector?
                    group_agg[new_col_base + '_max'] = group.loc[selector, col].max()
                    group_agg[new_col_base + '_count'] = group.loc[selector, col].count()
                    group_agg[f'cell_z__mm_at_{new_col_base}_max'] = group.loc[lambda df: df.loc[selector, col].idxmax(), 'cell_z__mm']
                    group_agg[f'{new_col_base}_zlim_max'] = group.loc[selector, 'cell_z__mm'].max()
                    group_agg[f'{new_col_base}_zlim_min'] = group.loc[selector, 'cell_z__mm'].min()

                    #print('Check validity of integration limits:')
                    #print(f'{new_col_base}: '
                    #      f'requested limits: {cell_z_integrate_lim}, '
                    #      f'data limits {group_agg[f"{new_col_base}_zlim_max"], group_agg[f"{new_col_base}_zlim_min"]}')
            #display(len(pd.Series(group_agg).index))
            #return pd.Series(group_agg) # somehow with name additions this fails if more than one aggregated row --> apply wll stack to Series instead of Dataframe
            return pd.DataFrame([group_agg])

        df_positions_selected = self.df_positions.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
                & (
                    (df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round) ==
                     cell_y_round__mm_float
                     )
                )
            # apply this later during apply_integrate_z for col specific z_lims
            # shouldnt affect grouped as long as cols_agg_first is not z-sensitive
            # might be slower though - come back to old faster with checking multiple_cell_z_lims
                #& (df.cell_z_round__mm >= min(cell_z_integrate_lims))
                #& (df.cell_z_round__mm <= max(cell_z_integrate_lims))
        )]

        #print(cell_z_integrate_lims)
        multiple_cell_z_lims = len([list(x) for x in set(tuple(x) for x in cell_z_integrate_lims)]) > 1
        if not multiple_cell_z_lims:
            df_positions_selected = df_positions_selected.loc[lambda df:
                (df.cell_z_round__mm >= min(cell_z_integrate_lims[0]))
                & (df.cell_z_round__mm <= max(cell_z_integrate_lims[0]))
            ]

        if len(df_positions_selected.index) == 0:
            warnings.warn(f'No positions selected to be integrated for id_sample={id_sample}, id_scans={id_scans}, cell_y_round__mm={cell_y_round__mm_float}')
            display(self.df_positions.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round))
            return pd.DataFrame()

        grouped = df_positions_selected.groupby(['id_sample', 'id_scan'])
        agg1 = grouped.apply(lambda group: apply_integrate_z(
            group,
            cols_integrate=xrf_waxs_cols_integrate,
            cell_z_integrate_lims=cell_z_integrate_lims,
            cell_z_integrate_lims_label=cell_z_integrate_lims_label,
            multiple_cell_z_lims=multiple_cell_z_lims,
        )).reset_index(level=-1, drop=True) # remove additional index created during apply (see above error with Series)
        agg1 = agg1.drop(columns=cols_agg_first, errors='ignore')
        agg2 = grouped[cols_agg_first].first()
        cell_z_integrate_lims_flattened = sum(cell_z_integrate_lims, [])
        #print('cell_z_integrate_min__mm not sensitive for name_peak-specific cell_z_integrate_lims')
        agg2.loc[:, 'cell_z_integrate_min__mm'] = min(cell_z_integrate_lims_flattened)
        agg2.loc[:, 'cell_z_integrate_max__mm'] = max(cell_z_integrate_lims_flattened)
        """
        agg2 = grouped[xrf_waxs_cols_integrate].agg(['max', 'count', ])
        agg2.columns = ['_'.join(col) for col in agg2.columns]

        agg3s = []
        for xrf_waxs_col_integrate in xrf_waxs_cols_integrate:
            #display(grouped[xrf_waxs_col_integrate].idxmax().dropna().values.shape)
            #display(df_positions_selected.index)
            agg3s += [
                df_positions_selected\
                    .loc[
                        grouped[xrf_waxs_col_integrate].idxmax().dropna().values,
                        'cell_z__mm'
                    ]\
                    .rename(f'cell_z__mm_at_{xrf_waxs_col_integrate}_max').reset_index('id_position', drop=True)
            ]
        """
        """ # stoe in class df_scans still needs handling of rerun (drop columns) + concating of changed columns
        self.df_scans =  pd.concat([
            self.df_scans,
            agg1,
            agg2,
        ], axis=1)
        """
        #display(agg1)
        #display(agg2)
        # return result as separate df
        df_scans_selected = self.df_scans.loc[
            lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
            ),
            lambda df: ~df.columns.isin(cols_agg_first)  # cell_y__mm also in df_scans
        ]

        df_out = pd.concat([
            df_scans_selected,
            agg1,
            agg2,
            #*agg3s,
        ], axis=1)

        if include_end_reason is not None:
            df_out = df_out.loc[lambda df: df.end_reason.isin(['SUCCESS'])]

        return df_out

    def integrate_along_y(
            self,
            id_sample,
            id_scans,
            df_positions_integrated: Optional[pd.DataFrame] = None,
            waxs_name_peaks: Optional[list] = None,
            xrf_name_peaks: Optional[list] = None,
            xrf_waxs_cols_integrate: Optional[list] = None,
            cols_agg_first=None,
            integrate_data_selectors: Optional[dict] = None,
            **kwargs,
    ):
        """
        integrate_along_z must be performed beforehand
        # kwargs of integrate_along_z
        Returns: df_positions_integrated_z aggregated df_positions_integrated_z_y
        """
        #if cols_agg_first is None:
        #    cols_agg_first = ['id_position_y', 'cell_y__mm', 'cell_y_round__mm', 'land_channel', ]
        if isinstance(id_scans, int):
            id_scans = [id_scans]
        if xrf_waxs_cols_integrate is None:
            if waxs_name_peaks is None:
                waxs_name_peaks = ['intensity_integrate_' + name_peak_base for name_peak_base in
                                   analysis_parameters.dict_waxs_peak_integration.keys()]
            if xrf_name_peaks is None:
                xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak_base for name_peak_base in
                                  analysis_parameters.dict_xrf_peak_integration.keys()]
            xrf_waxs_cols_integrate = [*xrf_name_peaks, *waxs_name_peaks]

        if df_positions_integrated is None:
            df_positions_integrated = self.integrate_along_z(
                id_sample=id_sample,
                id_scans=id_scans,
                waxs_name_peaks=waxs_name_peaks,
                xrf_name_peaks=xrf_name_peaks,
                xrf_waxs_cols_integrate=xrf_waxs_cols_integrate,
                **kwargs,
            )

        integrate_data_selectors_multiple = tools.allow_multiple_selectors(
            selectors=integrate_data_selectors,
            len_selectors_required=len(xrf_waxs_cols_integrate),
            default_selector=['all'],
            of_kind='integrate_along_y integrate_data_selector'
        )

        def apply_integrate_y(group, cols_integrate):
            group_agg = {}
            for col, col_integrate_data_selectors in zip(cols_integrate, integrate_data_selectors_multiple):  # group.columns if col !=x_col]:
                for integrate_data_selector in col_integrate_data_selectors:
                    selector = group.assign(all_true=True).all_true #slice(None)

                    # additional selector
                    if integrate_data_selector != 'all':
                        selector = ((selector) & (group[integrate_data_selector]))

                    new_col_base = col + ('_' + integrate_data_selector if integrate_data_selector != 'all' else '')

                    if len(group.loc[selector, col].dropna().index) == 0:
                        group_agg[new_col_base + '_integrate_y'] = np.nan
                        #group_agg[new_col_base + '_max'] = np.nan
                        group_agg[new_col_base + '_integrate_y_count'] = np.nan
                        group_agg[new_col_base + '_integrate_y_normcount'] = np.nan
                        group_agg[new_col_base + '_integrate_y_sum'] = np.nan
                        group_agg[new_col_base + '_integrate_y_sumnormcount'] = np.nan
                        #group_agg[f'cell_z__mm_at_{col}_max'] = np.nan
                        continue

                    group_agg[new_col_base + '_integrate_y'] = scipy.integrate.simpson(
                        group.loc[selector, col ],
                        x=group.loc[selector, 'cell_y__mm'])
                    group_agg[new_col_base + '_integrate_y_count'] = group.loc[selector, col.split('_integrate_z')[0] + '_count'].sum()
                    group_agg[new_col_base + '_integrate_y_normcount'] = group_agg[new_col_base + '_integrate_y'] / group_agg[new_col_base + '_integrate_y_count']
                    # in case selector is neglecting some points rather use sum of points than simps integral
                    group_agg[new_col_base + '_integrate_y_sum'] = group.loc[selector, col].sum()
                    group_agg[new_col_base + '_integrate_y_sumnormcount'] = group_agg[new_col_base + '_integrate_y_sum'] / \
                                                                         group_agg[new_col_base + '_integrate_y_count']
            return pd.Series(group_agg)

        df_positions_selected = df_positions_integrated.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
                #& (df.cell_z__mm >= min(cell_z_integrate_lims))
                #& (df.cell_z__mm <= max(cell_z_integrate_lims))
        )]
        if len(df_positions_selected.index) == 0:
            warnings.warn(f'No positions selected to be integrated for id_sample={id_sample}, id_scans={id_scans}, cell_y_round__mm={cell_y_round__mm_float}')
            return pd.DataFrame()

        df_scans_selected = self.df_scans.loc[
            lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
            ),
            : #lambda df: ~df.columns.isin(cols_agg_first)  # cell_y__mm also in df_scans
        ]

        agg1 = df_positions_selected.groupby(['id_sample', 'id_scan']).apply(
            lambda group: apply_integrate_y(group, cols_integrate=xrf_waxs_cols_integrate))

        df_out = pd.concat([
            df_scans_selected,
            agg1,
            #agg2,
            # *agg3s,
        ], axis=1)

        return df_out

    def plot_mesh_map_waxs(
            self,
            discard_default_value: float = np.nan,
            z_col_base: str = 'intensity',
            #name_peak_base: str = 'IrB_3.26',
            name_peak: str = 'intensity_integrate_IrB_3.26',
            data_manipulation: Optional[callable] = None,
            **kwargs,
    ):
        z_col = name_peak  # get_integrate_col_name(z_col_base, name_peak_base)

        if '_integrate_' not in name_peak:
            raise ValueError(f'only waxs maps for integrate columns not for {name_peak}')
        name_peak_base = name_peak.split('_integrate_')[1]

        def handle_discarded(
                data_df,
                data_col=z_col,
                discard_col: Optional[str] = None,
                discard_default_value=discard_default_value,
        ):
            if discard_col is None:
                discard_col = data_col + '_discard'

            data_df.loc[lambda df: df[discard_col] == 1, data_col] = discard_default_value
            return data_df

        if data_manipulation is not None:
            data_manipulation = data_manipulation
        elif discard_default_value is not None:
            data_manipulation = handle_discarded
        else:
            data_manipulation = None

        self.plot_mesh_map(
            z_col=z_col,
            data_manipulation=data_manipulation,
            material=name_peak_to_material(name_peak_base),
            **kwargs,
        )

    def plot_mesh_map(self, **kwargs):
        from rottcher_tracing.plotting import plot_templates
        plot_templates.plot_mesh_map(self, **kwargs)

    def get_df_positions_color(
            self,
            from_col: str = 'main_material',
            material_color_map: Optional[dict] = None,
            **kwargs,
    ):
        if 'color' in self.df_positions.columns:
            self.df_positions = self.df_positions.drop(columns=['color'])
        if from_col == 'main_material':
            if 'main_material' not in self.df_positions.columns:
                self.get_df_positions_main_material(**kwargs)
            self.df_positions = self.df_positions.join(pd.Series(material_color_map, name='color'), on='main_material')
            self.df_positions.loc[lambda df: df.color.isna(), 'color'] = 'tab:orange'

        elif from_col == 'id_sample':
            self.df_positions = self.df_positions.dataset.add_column('color', values='tab10', cmap_group='id_sample')\
                .return_dataset()
        else:
            if from_col not in self.df_positions.columns:
                if from_col not in self.df_scans.columns:
                    raise ValueError(f'from_col={from_col} must be contained in df_positions or df_scans')
                self.df_positions = self.df_positions.join(self.df_scans[from_col], on=['id_sample', 'id_scan'])
            self.df_positions = self.df_positions.dataset.add_column('color', values='tab10', cmap_group=from_col) \
                .return_dataset()

    def plot_eval_cmap_min_max(
            self,
            waxs_name_peaks=None,
            xrf_name_peaks=None,
            other_cols: Optional[list] = None,
            plot_style=None,
            export_plot=False,
            export_folder='06_peak_integration',
            fig_number=None,
    ):
        def get_cmap_min_max_plot(
                x_col,
                xlim=None,
                vlines=None,
                ylim=None,
                plot_style=None,
        ):
            if ylim is None:
                ylim = [-0.3, 0.]

            plot_style = tools.get_default_dict(
                dict_default=dict(
                    style='singleColumn',
                    #add_margins={'left': 0.5, 'right': 1, 'top': 1},
                    #add_margins_between_subplots={'hspace': 3, 'wspace': 0.5},
                    #increase_fig_height=1,
                    interactive=False,
                ),
                dict_user=plot_style
            )

            with plt.rc_context(plot.get_style(**plot_style)):

                fig = plt.figure()
                ax = fig.add_subplot(111)

                if vlines is not None:
                    dict_norm = dict(
                        vmin=min(vlines),
                        vmax=max(vlines)
                    )
                else:
                    dict_norm = dict(
                        vmin=self.df_positions[x_col].min(),
                        vmax=self.df_positions[x_col].max()
                    )

                ax.scatter(
                    x_col,
                    'cell_z__mm',
                    data=self.df_positions,
                    s=1,
                    c=x_col,
                    cmap=cmc.batlow,
                    norm=colors.Normalize(**dict_norm),
                    #color='tab:blue',
                    label='',
                )
                ax.scatter(
                    x_col,
                    'cell_z__mm',
                    data=self.df_positions.loc[self.df_positions[x_col].idxmin()],
                    s=1,
                    color=(1/255, 25/255, 89/255),
                    label='integrated peak',
                )
                if x_col + '_discard' in self.df_positions.columns:
                    ax.scatter(
                        x_col,
                        'cell_z__mm',
                        data=self.df_positions.loc[lambda df: df[x_col + '_discard'] == True],
                        s=1,
                        color='tab:red',
                        label='discarded',
                    )

                if vlines is not None:
                    v = ax.vlines(
                        vlines,
                        ymin=ylim[0],
                        ymax=ylim[1],
                        color='black'
                    )
                if xlim is None:
                    xlim_data = ax.get_xlim()
                    xlim = [-xlim_data[1] * 0.05, xlim_data[1]]

                ax.set_ylim(ylim)
                ax.set_xlim(xlim)
                from rottcher_tracing.plotting import plot_templates
                ax.set_ylabel(plot_templates.label_z_cell__mm)
                ax.set_xlabel(plot_templates.label_intensity_au)
                ax.legend()

                if x_col.startswith('fx'):
                    title = 'XRF' + ' ' + x_col.split('integrate_')[1]
                elif x_col.startswith('intensity'):
                    title = 'WAXS' + ' ' + x_col.split('integrate_')[1]
                else:
                    title = '' + x_col

                ax.set_title(title)


                plot_templates.export_and_set_title(
                        title='cmap_limits_'+title.replace(' ', '_'),
                        fig=fig,
                        set_title=False,  # not satisfactory
                        export_plot=export_plot,
                        export_folder=export_folder,
                        export_format=['svg', 'png'],
                        fig_number=fig_number,
                )

                plt.show()

        #self.h5_data_columns = pd.read_excel(settings.path_to_h5_data_columns_xlsx)

        if waxs_name_peaks is None:
            waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                               analysis_parameters.dict_waxs_peak_integration.keys()]
        if xrf_name_peaks is None:
            xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                              analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']
        if other_cols is None:
            other_cols = []
        xrf_waxs_cols = xrf_name_peaks + waxs_name_peaks + other_cols

        for xrf_waxs_col in xrf_waxs_cols:
            row = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
            if np.isnan(row.cmap_min):

                # continue
                print(f'Evaluate and fill excel for {xrf_waxs_col}')
                get_cmap_min_max_plot(xrf_waxs_col, )  # ylim=ylim, hlines=hlines)

            else:
                print(f'Chosen cmap_min and cmap_max in excel for {xrf_waxs_col}')
                xlim_size = row.cmap_max - row.cmap_min
                xlim = [row.cmap_min - xlim_size * 0.3, row.cmap_max + xlim_size * 0.3]
                hlines = [row.cmap_min, row.cmap_max]
                print(hlines)
                get_cmap_min_max_plot(
                    xrf_waxs_col, xlim=xlim, vlines=hlines,
                    plot_style=plot_style,
                )


def apply_integrate_peaks(
        row,
        x_col: str,  # = 'q__A^-1',
        y_col: str,  # = 'intensity',
        methods: dict,  # Optional[dict] =None,
        display_result: bool = False,
        display_result_name_peak: Optional[str] = None,
        print_discard_message: bool = False,
        df_scan: pd.DataFrame = None,
        integrate_method: str = 'simps',
        ax_display: Optional[matplotlib.axes.Axes]=None,  # integrate display plot in existing figure
        ax_plot_style: Optional[dict] = None,
        print_info: bool = False,
):

    for col in [x_col, y_col]:
        if col not in row.index:
            raise ValueError(f'{col} not found in given dataframe: {row.index}')
        if not isinstance(row[x_col], np.ndarray):  # probably NaN
            warnings.warn(f'For {row.name} / {col} not found data only: {row[x_col]}')
            return row

    if y_col == 'intensity':
        # some waxs diffractograms failed recording
        unique_vals, unique_counts = np.unique(row[y_col], return_counts=True)

        if unique_vals[unique_counts.argmax()] == 0.:
            if unique_counts.max() / len(row[y_col]) > 0.5:
                #print(unique_counts, unique_counts.max() / len(row[y_col]))
                if df_scan is not None:
                    if 'FAILURE' not in df_scan.end_reason.tolist():
                        warnings.warn(f'WAXS recording failed for {row.name}. intensity==0 for at least 50%. '
                                      f'Scan finished with end_reason: {df_scan.end_reason.tolist()}')
                return row

    # functions for integration
    def select_bkg_min(
            _row,
            _y_bkg_select_idx_min,
            _n_points_bkg,
            _x_bkg_select,
            _name_peak,
            subscript='bkg_min',
    ):
        if _y_bkg_select_idx_min < int(_n_points_bkg / 2):
            # minimum at left edge
            # print(f'Minimum at left edge for {_row.name}, {name_peak}')
            # display_result = True  # safety control
            _bkg_min_selector = slice(0, _n_points_bkg)
            bkg_min_in_range = 'left'


        elif _y_bkg_select_idx_min > len(_x_bkg_select) - _n_points_bkg:
            # minimum at right egde
            # print(f'Minimum at right edge for {_row.name}, {name_peak}')
            # display_result = True  # safety control
            _bkg_min_selector = slice(len(_x_bkg_select) - _n_points_bkg, None)
            bkg_min_in_range = 'right'
        else:
            # default case use points around minimum
            _bkg_min_selector = slice(
                _y_bkg_select_idx_min - int(_n_points_bkg / 2),
                _y_bkg_select_idx_min + int(_n_points_bkg / 2)  # + n_points_bkg <-- this was wrong?
            )
            bkg_min_in_range = 'center'

        _row[get_integrate_col_name(
            y_col,
            _name_peak,
            param=colname_add_subscript(
                colname=x_col,
                subscript=subscript,
            ))] = _x_bkg_select[_y_bkg_select_idx_min]

        _row[get_integrate_col_name(
            y_col,
            _name_peak,
            param=colname_add_subscript(
                colname=x_col,
                subscript=subscript+'_in_range',
                remove_unit=True,
            ))] = bkg_min_in_range
        print(bkg_min_in_range) if print_info else ''
        return _row, _bkg_min_selector

    display_result_input = display_result
    for name_peak, method in methods.items():
        display_result = display_result_input  # reset to input value in case it has changed
        if display_result_name_peak is not None:
            if display_result_name_peak == name_peak:
                display_result = True
        y_col_integrated = get_integrate_col_name(y_col, name_peak)
        y_col_integrated_discard = get_integrate_col_name(y_col, name_peak, discarded=True)

        # each method must provide: x, y, y_bkg
        # if display_result must: x_display, y_display
        # optional: x_bkg_select, y_bkg_select, x_bkg_select2, y_bkg_select2,
        x = None
        y = None
        x_bkg_select = None
        y_bkg_select = None
        x_bkg_select2 = None
        y_bkg_select2 = None
        x_display = None
        y_display = None
        y_bkg = None
        n_points_bkg = method['n_points_bkg'] if 'n_points_bkg' in method.keys() else 10

        if 'integration_procedure' not in method.keys():
            raise ValueError('Peak integration requires integration_procedure parameter in method dict.'
                             ' Check analysis_parameters.py')

        #if 'peak_range' in method.keys():
        if method['integration_procedure'] == 'range_bkg_left_right':
            selector_peak_range = ((row[x_col] > method['peak_range'][0]) & (row[x_col] < method['peak_range'][1]))
            x = row[x_col][selector_peak_range]
            y = row[y_col][selector_peak_range]

            if display_result:
                peak_width = method['peak_range'][1] - method['peak_range'][0]
                selector_peak_display_range = ((row[x_col] > method['peak_range'][0] - peak_width) & (
                        row[x_col] < method['peak_range'][1] + peak_width))
                x_display = row[x_col][selector_peak_display_range]
                y_display = row[y_col][selector_peak_display_range]

            def select_bkg(arr, _n_points_bkg):
                return np.append(arr[:_n_points_bkg], arr[-_n_points_bkg:])

            if 'n_points_bkg_find_min' in method.keys():
                x_bkg_select_pre, y_bkg_select_pre, x_bkg_select, y_bkg_select, selector_x_y = [], [], [], [], []
                for location, selector in zip(['lower', 'upper'],
                                              [slice(None, method['n_points_bkg_find_min']),
                                               slice(-method['n_points_bkg_find_min'], None),
                                               ]):
                    x_bkg_select_site = x[selector]
                    y_bkg_select_site = y[selector]

                    y_bkg_select_site_idx_min = y_bkg_select_site.argmin()
                    #print(f'bkg_min_{location}')
                    row, bkg_min_selector = select_bkg_min(
                        _row=row,
                        _y_bkg_select_idx_min=y_bkg_select_site_idx_min,
                        _n_points_bkg=n_points_bkg,
                        _x_bkg_select=x_bkg_select_site,
                        _name_peak=name_peak,
                        subscript=f'bkg_min_{location}'
                    )

                    x_bkg_select_pre = np.append(x_bkg_select_pre, x_bkg_select_site,)
                    y_bkg_select_pre = np.append(y_bkg_select_pre, y_bkg_select_site,)
                    x_bkg_select = np.append(x_bkg_select, x_bkg_select_site[bkg_min_selector],)
                    y_bkg_select = np.append(y_bkg_select, y_bkg_select_site[bkg_min_selector],)

                    # inverted necessary first cut peak data from right then from left
                    if location == 'lower':
                        selector_x_y += [y_bkg_select_site_idx_min]
                    elif location == 'upper':
                        selector_x_y += [-method['n_points_bkg_find_min']+y_bkg_select_site_idx_min]

                x = x[slice(*selector_x_y)]
                y = y[slice(*selector_x_y)]
            else:
                x_bkg_select = select_bkg(x, n_points_bkg)
                y_bkg_select = select_bkg(y, n_points_bkg)

            #try:
            b_fit_bkg, m_fit_bkg = np.polynomial.polynomial.polyfit(
                x_bkg_select,
                y_bkg_select,
                1)
            #except Exception as e:
            #    display(x, x_bkg_select)
            #    #raise e


            y_bkg = x * m_fit_bkg + b_fit_bkg

            row[get_integrate_col_name(
                y_col,
                name_peak,
                param='bkg_slope')] = m_fit_bkg

        elif method['integration_procedure'] == 'part_range_bkg_range_min':
            if not all([key in method.keys() for key in ['bkg_range_min', 'peak_part_range']]):
                raise ValueError('Integration_procedure "range_bkg_left_right" '
                                 'requires "bkg_range_min", "peak_part_range".'
                                 ' Check analysis_parameters.py')
            selector_peak_part_range = (
                    (row[x_col] > method['peak_part_range'][0]) & (row[x_col] < method['peak_part_range'][1]))
            x = row[x_col][selector_peak_part_range]
            y = row[y_col][selector_peak_part_range]

            selector_bkg_range_min = (
                    (row[x_col] > method['bkg_range_min'][0]) & (row[x_col] < method['bkg_range_min'][1]))
            x_bkg_select = row[x_col][selector_bkg_range_min]
            y_bkg_select = row[y_col][selector_bkg_range_min]

            # get the index of the minimum value,
            # calculate the background level as the mean of the n_points_bkg points around the minimum value
            # (considering noise)
            # if min at edges consider n_points_bkg from the edge (not centered around min)
            y_bkg_select_idx_min = y_bkg_select.argmin()

            row, bkg_min_selector = select_bkg_min(
                _row=row,
                _y_bkg_select_idx_min=y_bkg_select_idx_min,
                _n_points_bkg=n_points_bkg,
                _x_bkg_select=x_bkg_select,
                _name_peak=name_peak,
                subscript='bkg_min_in_range',
            )
            x_bkg_select2 = x_bkg_select[bkg_min_selector]
            y_bkg_select2 = y_bkg_select[bkg_min_selector]

            y_bkg = np.full_like(x, y_bkg_select2.mean())

            if display_result:
                selector_peak_display_range = ((row[x_col] > method['peak_display_range'][0]) & (
                        row[x_col] < method['peak_display_range'][1]))
                x_display = row[x_col][selector_peak_display_range]
                y_display = row[y_col][selector_peak_display_range]

        elif method['integration_procedure'] == 'range_bkg_left_right':
            raise NotImplementedError('not developed yet.')
        elif method['integration_procedure'] == 'no_bkg':
            selector_peak_range = ((row[x_col] > method['peak_range'][0]) & (row[x_col] < method['peak_range'][1]))
            x = row[x_col][selector_peak_range]
            y = row[y_col][selector_peak_range]
            y_bkg = np.full(len(x), 0)  # only zero background
            if display_result:
                peak_width = method['peak_range'][1] - method['peak_range'][0]
                selector_peak_display_range = ((row[x_col] > method['peak_range'][0] - peak_width) & (
                        row[x_col] < method['peak_range'][1] + peak_width))
                x_display = row[x_col][selector_peak_display_range]
                y_display = row[y_col][selector_peak_display_range]
        else:
            raise NotImplementedError(f'Method "{method["integration_procedure"]}" not implemented with method={method}')

        y_bkgcorr = y - y_bkg

        row[get_integrate_col_name(
            y_col,
            name_peak,
            param=colname_add_subscript(
                colname=x_col,
                subscript='ycorr_max'
            ))] = x[y_bkgcorr.argmax()]

        row[get_integrate_col_name(
            y_col,
            name_peak,
            param='ybkg_mean')] = y_bkg.mean()

        y_col_integrated_discard_value = False
        if 'discard' in method.keys():
            for index, discard_rule in method['discard'].items():
                # print(discard)
                if 'x_ymax_greater' in discard_rule.keys():
                    x_ymax = x[y.argmax()]
                    row[get_integrate_col_name(
                        y_col,
                        name_peak,
                        param=colname_add_subscript(
                            colname=x_col,
                            subscript='yraw_max'
                        ))] = x_ymax

                    if 'relative_height_exp_peak_pos' not in discard_rule.keys():
                        if x_ymax > discard_rule['x_ymax_greater']:
                            # print(f'{name_peak}, {row.name}: ', discard['message'], '\t', '\t', x[y.argmax()], '>', discard['x_ymax_greater'])
                            print(f"{row.name}, {name_peak}:  {discard_rule['message']} "
                                  f"\t {x[y.argmax()]} > {discard_rule['x_ymax_greater']}") if print_discard_message else ''
                            y_col_integrated_discard_value = True
                    else:
                        y_bkgcorr_max = y_bkgcorr.max()
                        x_atleast_ycorr_max_half_idx = np.abs(
                            (x - discard_rule['relative_height_exp_peak_pos']['x_exp_peak_pos'])).argmin()
                        y_x_atleast_ycorr_max_half = y_bkgcorr[x_atleast_ycorr_max_half_idx]
                        ratio_y_peak_y_x_atleast = y_x_atleast_ycorr_max_half / y_bkgcorr_max

                        row[get_integrate_col_name(
                            y_col,
                            name_peak,
                            param=colname_add_subscript(
                                colname=x_col,
                                subscript=f'relheight_'
                                          f"{discard_rule['relative_height_exp_peak_pos']['x_exp_peak_pos']}",
                            ))] = ratio_y_peak_y_x_atleast
                        row[get_integrate_col_name(
                            y_col,
                            name_peak,
                            param='bkg_std'
                            )] = y_bkg_select.std()
                        row[get_integrate_col_name(
                            y_col,
                            name_peak,
                            param='ycorr_max'
                            )] = y_bkgcorr_max

                        if x_ymax > discard_rule['x_ymax_greater']:
                            if 'bkg_std_default' in discard_rule.keys():
                                y_bkg_consider = discard_rule['relative_height_exp_peak_pos']['bkg_std_default']
                            else:
                                y_bkg_consider = y_bkg_select.std()
                            considered_as_peak = y_bkgcorr_max > (
                                     y_bkg_consider *
                                     discard_rule['relative_height_exp_peak_pos']['to_apply_peak_height_atleast_std_bkg']
                                   )
                            print(y_bkgcorr_max, '>',y_bkg_select.std(),
                                  '*',
                                  discard_rule['relative_height_exp_peak_pos']['to_apply_peak_height_atleast_std_bkg'],
                                  '=',considered_as_peak, ratio_y_peak_y_x_atleast)  if print_info else ''
                            if (considered_as_peak and ratio_y_peak_y_x_atleast
                                    < discard_rule['relative_height_exp_peak_pos']['atleast_relative_to_ycorr_max']
                            ):
                                print(f"{row.name}, {name_peak}:  {discard_rule['message']} "
                                      f"\t {ratio_y_peak_y_x_atleast} <"
                                      f"{discard_rule['relative_height_exp_peak_pos']['atleast_relative_to_ycorr_max']}"
                                      f"and {x[y.argmax()]} > {discard_rule['x_ymax_greater']}") \
                                    if print_discard_message else ''
                                y_col_integrated_discard_value = True

                if 'x_ybkgmax_lower' in discard_rule.keys():
                    x_ybkgmax = x[y_bkgcorr.argmax()]
                    row[get_integrate_col_name(
                        y_col,
                        name_peak,
                        param=colname_add_subscript(
                            colname=x_col,
                            subscript='ybkgmax'
                        ))] = x_ybkgmax
                    if x_ybkgmax < discard_rule['x_ybkgmax_lower']:
                        print(f"{row.name}, {name_peak}:  {discard_rule['message']} "
                              f"\t {x[y_bkgcorr.argmax()]} < {discard_rule['x_ybkgmax_lower']}") if print_discard_message else ''
                        y_col_integrated_discard_value = True

        peak_integrate_methods = {
            'trapz': np.trapz(y - y_bkg, x),
            'simps': scipy.integrate.simpson(y=y - y_bkg, x=x),
        }
        if peak_integrate_methods['simps'] == peak_integrate_methods['trapz'] == 0:
            peak_integrates_deviation = 1
        else:
            peak_integrates_deviation = peak_integrate_methods['trapz'] / peak_integrate_methods['simps']
        #if peak_integrates_deviation > 1.1 or peak_integrates_deviation < 0.9:
        #    warnings.warn(f'{row.name}/{name_peak}: trapz/simps > 10% deviation: {peak_integrates_deviation}')
        # --> results in a lot of additional output
            # display_result = True --> requires calculations of background x_display,y_display before
        #else:
        #    print(f'{row.name}/{name_peak}: trapz/simps = {peak_integrates_deviation}')
        # select method for further
        row[get_integrate_col_name(
            y_col,
            name_peak,
            param='trapz_simps')] = peak_integrates_deviation

        peak_integrate = peak_integrate_methods[integrate_method]

        row[y_col_integrated] = peak_integrate
        row[y_col_integrated_discard] = int(y_col_integrated_discard_value)

        if display_result:
            with plt.rc_context(plot.get_style(**ax_plot_style)) if ax_plot_style is not None else plt.rc_context():
                if ax_display:
                    ax = ax_display
                else:
                    fig = plt.figure()
                    ax = fig.add_subplot(111)
                ax.plot(x_display, y_display, )
                ax.plot(x, y, label=f'peak {name_peak}, {row.name}, ' + (
                    f'{row.id_position_y}/{row.id_position_z}' if 'id_position_y' in row.index else ''))  # ')
                if x_bkg_select is not None:
                    ax.plot(x_bkg_select, y_bkg_select)
                if x_bkg_select2 is not None:
                    ax.plot(x_bkg_select2, y_bkg_select2)
                ax.plot(x, y_bkg, label='assumed bkg')
                ax.fill_between(x, y, y_bkg, alpha=0.2, label=f'area: {Decimal(peak_integrate):.2E}')

                if not ax_display:
                    ax.legend()
                    ylim_min, ylim_max = ax.get_ylim()
                    if ylim_max > y.max()*1.2:
                        ax.set_ylim(0-y.max()*0.05, y.max()*1.2)
                    # ax.errorbar(qs_sel[0], ints_sel.mean(axis=0), yerr=ints_sel.std(axis=0))

                    plt.show()
                    # display(fig)

    return row


def get_h5_data_columns():
    """
    from esrf_lib import esrf_data, analysis_parameters
    from importlib import reload
    reload(esrf_data)
    reload(analysis_parameters)
    esrf_data.get_h5_data_columns()
    """
    self = h5Data()
    self.load_stored_processed_data()

    id_sample, id_scan, id_position = ('3_X5', 99, 1)  # random
    self.load_raw_data(
        id_sample=id_sample,
        id_scan=id_scan,
        id_position=id_position,
        which_waxs_xrf='xrf',
    )
    self.load_raw_data(
        id_sample=id_sample,
        id_scan=id_scan,
        id_position=id_position,
        which_waxs_xrf='waxs',
    )

    row = self.df_positions.loc[(id_sample, id_scan, id_position)].copy()
    row = apply_integrate_peaks(
        row=row,
        x_col='q__A^-1',
        y_col='intensity',
        methods=analysis_parameters.dict_waxs_peak_integration,
    )
    row = apply_integrate_peaks(
        row=row,
        x_col='E_xrf__keV',
        y_col='fx_det0_norm',
        methods=analysis_parameters.dict_xrf_peak_integration,
    )
    h5_data_cols = sorted([col for col in row.index if '_integrate_' in col])

    h5_data = []

    for col in h5_data_cols:

        if 'intensity_' in col:
            h5_group = 'p3_peaks_integrate'
            which_xrf_waxs = 'waxs'
            if not any([name_peak in col for name_peak in analysis_parameters.dict_waxs_peak_integration.keys()]):
                print(f'Couldnt find waxs peak {col}. Removing it from excel list')
                continue
        elif 'fx_det0_norm_' in col:
            h5_group = 'fx_det0_peaks_integrate'
            which_xrf_waxs = 'xrf'
            if not any([name_peak in col for name_peak in analysis_parameters.dict_xrf_peak_integration.keys()]):
                print(f'Couldnt find xrf peak {col}. Removing it from excel list')
                continue
        else:
            raise ValueError(f'col {col} can\'t be interpreted')

        h5_path = f'{h5_group}/{col}'
        h5_file = 'processed'
        rest = '0\t1\t0\t0\t1\t0'.split('\t')

        dtype = 'float'
        if 'discard' in col:
            prio = 10
            dtype = 'int'
        elif 'param' in col:
            prio = 10
            if 'in_range' in col:
                dtype = 'str'
        else:
            prio = 1
            if 'Ir' in col:
                prio -= 1
            if which_xrf_waxs == 'waxs':
                prio += 5
        h5_data += [[prio, col, h5_group, h5_path, h5_file, dtype, ] + rest]
        # print(f'{col}\t{h5_group}\t{h5_path}\t{h5_file}\t{dtype}\t{rest}')

    df = pd.DataFrame(h5_data).sort_values(by=[0, 1]).drop(columns=0)
    display(df)
    df.to_clipboard(index=False, header=False)
    print('Copied content to clipboard')
