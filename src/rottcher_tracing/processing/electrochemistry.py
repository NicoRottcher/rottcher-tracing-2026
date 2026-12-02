import pandas as pd
import numpy as np
from pathlib import Path
import os
import copy


from rottcher_tracing.processing.biologic_techniques import technique_params
from rottcher_tracing import tools
"""
Indexes:
    id_sample = sample id
    Nb = number of batch / mps_file
    Nl = number of loop using loop function in batch list
    Ne = number of technique in batch list
    Ns = number of sequence (subtechnique) in MB --> problem with sequence loops
    Ns_li = number sequence loop insensitive 
    id_data_ec = index of datapoint within a technique
"""

def list_files_by_creation_date(folder_path, reverse=False):
    # Get all files in the folder
    files = os.listdir(folder_path)
    # Sort files based on their creation time
    sorted_files = sorted(files, key=lambda x: os.path.getctime(os.path.join(folder_path, x)), reverse=reverse)
    return sorted_files


def _process_mps(
        fn: str,
        encoding: str = "windows-1252",
        load_data: bool = False,
        load_type: str = None,
):
    file_magic = "EC-LAB SETTING FILE\n"
    with open(fn, "r", encoding=encoding) as mps_file:
        assert mps_file.readline() == file_magic, "Invalid file magic."
        mps = mps_file.read()
    n_linked_techniques, software_versions, filename, settings, *techniques = mps.split("\n\n")
    print(f'\t\tFound {len(techniques)} techniques.')

    n_linked_techniques = int(n_linked_techniques.strip().split()[-1])
    assert len(techniques) == n_linked_techniques, "Inconsistent file."
    filename = filename.split(" : ")[-1]
    techniques = _process_techniques(techniques)

    return filename, n_linked_techniques, techniques


def _process_techniques(techniques: list[str]) -> dict:
    """Processes the techniques.

    Parameters
    ----------
    techniques
        A list of the linked techniques.

    Returns
    -------
    dict
        The processed techniques, indexed by technique number.

    """
    processed_techniques = {}
    for technique in techniques:
        technique_num, technique_name, *params = technique.split("\n")
        technique_num = technique_num.split(" : ")[-1]
        #print(params)
        technique, params_keys = technique_params(technique_name, params)
        #print(params_keys)  # check if all params from mps file are detected
        # The sequence param columns are always allocated 20 characters.
        n_sequences = int(len(params[0]) / 20)
        params_values = []
        for seq in range(1, n_sequences):
            values = []
            for param in params:
                try:
                    val = float(param[seq * 20: (seq + 1) * 20])
                except ValueError:
                    val = param[seq * 20: (seq + 1) * 20].strip()
                values.append(val)
            params_values.append(values)
        params = [dict(zip(params_keys, values)) for values in params_values]
        processed_techniques[technique_num] = {
            "technique": technique,
            "params": params,
        }
    return processed_techniques


def _process_mpt(file_path, timezone, debug=False):
    """
    """
    with open(file_path) as f:
        lines = f.read().split('\n')
    mpt_params = {
        't_start__timestamp': None,
        'path_setting_file': None,
        'n_loops': None,
    }
    nb_header_lines = None
    for n, line in enumerate(lines):
        param = line.split(' : ')[0]
        value = line.split(' : ')[1] if len(line.split(' : ')) > 1 else None
        if param == 'Nb header lines':
            nb_header_lines = int(value) - 1
        elif param == 'Acquisition started on':
            mpt_params['t_start__timestamp'] = pd.to_datetime(value, format='%m/%d/%Y %H:%M:%S.%f').tz_localize(tz=timezone)
        elif param == 'Loaded Setting File':
            mpt_params['path_setting_file'] = value
        elif param == 'Number of loops':
            """        
            Number of loops : 2
            Loop 0 from point number 0 to 1292
            Loop 1 from point number 1293 to 1413
            """
            mpt_params['n_loops'] = value
            mpt_params['n_loop_limits'] = {}
            for n_loop in range(int(mpt_params['n_loops'])):
                # print(n_loop, lines[n+1+n_loop])
                line_loop = lines[n + 1 + n_loop]
                if not ' from point number ' in line_loop:
                    raise Exception(
                        f'Error detecting loop lines, should be of shape "Loop 0 from point number 0 to 1292" but is {line_loop}')
                if not n_loop == int(line_loop.split('from point number')[0].strip('Loop ')):
                    raise Exception('Wrong loop!')
                # print(line_loop.split(' from point number ')[1])
                id_loop_min = int(line_loop.split(' from point number ')[1].split(' to ')[0].strip(' '))
                id_loop_max = int(line_loop.split(' from point number ')[1].split(' to ')[1].strip(' '))
                # print(id_loop_min, id_loop_max)
                mpt_params['n_loop_limits'][n_loop] = [id_loop_min, id_loop_max]

        if nb_header_lines is not None:
            if n == nb_header_lines:
                # display(line)
                break

    mpt_data = pd.read_csv(file_path,
                           skiprows=nb_header_lines,
                           header=0,
                           sep='\t',
                           encoding='ANSI') \
                   .loc[:, lambda col: col.columns[
                                       :-1]]  # additional \t at end of header line lead to NaN as last column --> remove it

    if 'Ns' not in mpt_data.columns:
        ##print('jooooo')
        # Ns set only for Mb techniques
        mpt_data.loc[:, 'Ns'] = 0
    # else:
    #    print('yes Ns',mpt_data.loc[:, 'Ns'].isna().any() )
    # display(mpt_data.iloc[:10])

    n_loop_filtered_Nl = 0
    if not 'n_loop_limits' in mpt_params.keys():
        mpt_data.loc[:, 'Nl'] = n_loop_filtered_Nl
    else:
        for count_loops, (n_loop, (id_loop_min, id_loop_max)) in enumerate(mpt_params['n_loop_limits'].items()):
            # print(n_loop, id_loop_min, id_loop_max)
            mpt_data.loc[mpt_data.iloc[id_loop_min:id_loop_max + 1].index, 'n_loop'] = n_loop

            # Fail: loop detected although only Ns counts up (for 07_MB 20250325).
            # Differentiate n_loop and n_loop_filtered_Nl by a change in Ns and n_loop.
            print(n_loop, (id_loop_min, id_loop_max), n_loop_filtered_Nl) if debug else ''
            mpt_data.loc[mpt_data.iloc[id_loop_min:id_loop_max + 1].index, 'Nl'] = n_loop_filtered_Nl

            # Check change in Ns and n_loop at end of given index for next loop
            # Does change in Ns (-Ns.diff(-2)) with n_loop is
            #     negative = actual loop: in the next loop it starts with first/previous sequence
            #     zero = actual loop: in the next loop directly continue with the same sequence (can happen due to error skipping)
            #     positive = failed n_lopp increase: skip because this is just change in Ns not Nl (could only happen due to error skipping, but unlikely?)
            # unless it is the last n_loop
            if count_loops < len(mpt_params['n_loop_limits']) - 1:
                # Check for next n_loop whether n_loop_filtered_Nl increases,
                # print(-mpt_data.Ns.diff(-1).iloc[id_loop_max])
                # print(-mpt_data.Ns.diff(-2).iloc[id_loop_max])
                # print(-mpt_data.Ns.diff(-2).iloc[id_loop_max])
                # print(-mpt_data.Ns.diff(-3).iloc[id_loop_max])
                # print(-mpt_data.Ns.diff(-4).iloc[id_loop_max])
                if -mpt_data.Ns.diff(-2).iloc[id_loop_max] <= 0:
                    n_loop_filtered_Nl += 1

    return mpt_params, mpt_data


class eclab_batch:

    def __init__(self, ):  # path, id_sample):
        # self.path = Path(path)
        # self.id_sample = id_sample
        self.exp_ec_batch = pd.DataFrame()
        self.exp_ec = pd.DataFrame()
        self.data_ec = pd.DataFrame()

        # self.read_path()

    def add_sample_data(
            self,
            path,
            id_sample,
            timezone,
            mpt_filename_add='',  # '_C01'
            debug=False,
    ):
        print(f'Load EC data for {id_sample}')
        # List all files in the specified folder
        # all_files = list_files_by_creation_date(self.path)

        # Filter files with specific extensions
        # mps_files = [file for file in all_files if file.endswith('.mps')]
        mps_files = tools.list_files(
            path=path,
            file_extension='.mps',
            include_subfolder=True
        )

        print(f'Found {len(mps_files)} mps files')

        # Create a dictionary to store mps and their corresponding mpt files
        dict_batches = []  # batch information
        dict_techniques = []  # technique information
        list_data = []
        id_technique = 0

        name_batches = [file.stem for file in mps_files]
        for n_mps, (mps_file, name_batch) in enumerate(zip(mps_files, name_batches)):
            # Extract the base name (without .mps extension)
            #name_batch = mps_file.stem  # os.path.splitext(mps_file)[0]

            print(f'\tRead {mps_file}')

            # print(name_batch)
            filename, n_linked_techniques, techniques = _process_mps(fn=mps_file)  # self.path /
            # print(filename, n_linked_techniques, techniques)

            # mpt_files = [file for file in all_files if file.endswith('.mpt') and file[:len(name_batch)] == name_batch]
            mpt_files_paths = tools.list_files(
                path=mps_file.parent,
                file_extension='.mpt',
                include_subfolder=False
            )
            name_batches_same_but_longer = [name for name in name_batches
                                            if len(name) > len(name_batch)  # remove itself and ensure longer name
                                            and name[:len(name_batch)] == name_batch  # ensure start is same with name_batch
                                            ]
            #print(name_batches_same_but_longer)

            mpt_files = [mpt_file.name for mpt_file in mpt_files_paths
                         if mpt_file.name[:len(name_batch)] == name_batch
                            # remove files from other mps files with same start of name
                            and all([mpt_file.name[:len(name)] != name for name in name_batches_same_but_longer])
                         ]
            #print([[mpt_file.name[:len(name)] != name for name in name_batches_same_but_longer] for mpt_file in mpt_files])

            # check if mps was actually executed and produced data
            if len(mpt_files) == 0:
                print(f"\tNo corresponding mpt files found for {mps_file}. Skip batch.")
                continue

            # check whether all techniques are executed
            expected_mpt_techniques = []
            for num, technique in techniques.items():
                if technique["technique"] not in {"LOOP", "WAIT"}:
                    if len(techniques) == 1:
                        name_mpt_expected = '%s.mpt' % name_batch
                    else:
                        name_mpt_expected = '%s_%s_%s.mpt' % (name_batch,
                                                              ('0' + str(num)) if int(num) < 10 else num,
                                                              technique['technique'])
                    if name_mpt_expected not in mpt_files:
                        print(f'Not found: {name_mpt_expected}')
                        continue

                    expected_mpt_techniques.append(name_mpt_expected)
                    techniques[num]['mpt_file'] = name_mpt_expected

            if len(mpt_files) != len(expected_mpt_techniques):
                if len(mpt_files) < len(expected_mpt_techniques):
                    print(
                        f"\tIncomplete set of mpt files found for {mps_file}, technique not completely executed? Skip batch.")
                    continue
                elif len(mpt_files) > len(expected_mpt_techniques):
                    print(f"\tFor {mps_file} found more ({len(mpt_files)}) mpt than expected ({len(expected_mpt_techniques)}). Skip batch.")
                    continue

            dict_techniques_batch = []
            dict_loops_per_Ne = {}  # required to match loops for each Ne correctly
            for num, technique in techniques.items():
                if technique["technique"] not in {"LOOP", "WAIT"}:
                    print('Ne ', int(num)) if debug else ''
                    mpt_params, mpt_data = _process_mpt(
                        mps_file.parent / technique['mpt_file'],
                        timezone=timezone,
                        debug=debug
                    )

                    # if 'cycle number' not in mpt_data.columns:
                    #        mpt_data.loc[:, 'cycle number'] = 0
                    # if 'z cycle' not in mpt_data.columns:
                    #        mpt_data.loc[:, 'z cycle'] = 0

                    # mpt_data.loc[:, 'id_technique'] = id_technique+mpt_data['Ns']#+mpt_data['z cycle']#+mpt_data['cycle number']
                    mpt_data.loc[:, 'Ne'] = int(num)
                    mpt_data.loc[:, 'Nb'] = n_mps

                    if any(mpt_data.index != mpt_data.sort_values(by=['time/s']).index):
                        raise ValueError('.mpt data not sorted according to time/s column')
                    mpt_data.loc[:, 'Ns_diff'] = mpt_data.Ns.diff(1)
                    mpt_data.loc[lambda df: df.index == df.iloc[[0]].index[0], 'Ns_diff'] = 0
                    mpt_data.loc[lambda df: df.Ns_diff > 0, 'Ns_diff'] = 1
                    mpt_data.loc[lambda df: df.Ns_diff < 0, 'Ns_diff'] = 1
                    mpt_data.loc[:, 'Ns_li'] = mpt_data.Ns_diff.cumsum()  # Ns_li Ns counter loop insensitive --> counts further up if Ns is repeated

                    mpt_data = mpt_data.assign(id_sample=id_sample).reset_index().rename(
                        columns={'index': 'id_data_ec'}).set_index(['id_sample', 'Nb', 'Nl', 'Ne', 'Ns_li',
                                                                    'id_data_ec'])  # .reset_index().set_index(['Nl', 'Ne', 'Ns', 'id_data_ec'])
                    # Combine different pot_cols
                    for pot_col in ['Ewe/V', '<Ewe/V>', '<Ewe>/V']:  # |Ewe|/V
                        if pot_col in mpt_data.columns:
                            if 'E_cell__V' in mpt_data.columns:
                                if mpt_data.loc[lambda df: df[pot_col].notna(), 'E_cell__V'].notna().any:
                                    display(mpt_data.loc[
                                            lambda df: df[pot_col].notna(),
                                            ['Ewe/V', '<Ewe/V>', '<Ewe>/V', 'E_cell__V']])
                                    raise NameError('E_cell__V already written.')
                            mpt_data.loc[lambda df: df[pot_col].notna(), 'E_cell__V'] = \
                                mpt_data.loc[lambda df: df[pot_col].notna(), pot_col]
                    for current_col in ['<I>/mA', 'I/mA', ]:  # '|I|/A'
                        if current_col in mpt_data.columns:
                            if 'I__A' in mpt_data.columns:
                                if mpt_data.loc[lambda df: df[pot_col].notna(), 'I__A'].notna().any:
                                    display(mpt_data.loc[
                                            lambda df: df[pot_col].notna(),
                                            ['<I>/mA', 'I/mA', 'I__A']])
                                    raise NameError('I__A already written.')
                            mpt_data.loc[lambda df: df[current_col].notna(), 'I__A'] = \
                                mpt_data.loc[lambda df: df[current_col].notna(), current_col]
                    list_data.append(mpt_data)

                    def get_current_Ns_li_max():
                        Ns_lis = []
                        for row in dict_techniques_batch:
                            if row['Nb'] == n_mps \
                                    and row['Nl'] == 0 \
                                    and row['Ne'] == int(num):
                                Ns_lis += [row['Ns_li']]
                        # print(Ns_lis)
                        if len(Ns_lis) == 0:
                            return 0
                        return max(Ns_lis)

                    for sub_technique in technique['params']:
                        #display(sub_technique)#technique['params'])
                        if 'Ns' not in sub_technique.keys():  # number of sequence
                            sub_technique['Ns'] = 0
                            sub_technique['Ns_li'] = 0
                        else:
                            sub_technique['Ns'] = int(sub_technique['Ns'])
                            # in case there was already a loop in the sequence Ns_li != Ns
                            sub_technique['Ns_li'] = get_current_Ns_li_max() + 1
                        #if 'Nsl' not in sub_technique.keys():  # number of loop in sequence
                        #    sub_technique['Nsl'] = 0
                        if technique["technique"] == 'MB':
                            if not 'ctrl_type' in sub_technique.keys():
                                raise NameError('Not found column ctrl_type in sub_technique parameter')
                            if sub_technique['ctrl_type'] == 'Loop':

                                if not 'ctrl_seq' in sub_technique.keys():
                                    raise NameError('Not found column ctrl_seq in sub_technique parameter')
                                if not 'ctrl_repeat' in sub_technique.keys():
                                    raise NameError('Not found column ctrl_seq in sub_technique parameter')
                                repeat_from_Ns = int(sub_technique['ctrl_seq'])
                                Nsl_max = int(sub_technique['ctrl_repeat'])
                                print(f'\t\tDetected loop in MB from Ns={repeat_from_Ns} for {Nsl_max} repititions.')
                                repeated_techniques = [row for row in dict_techniques_batch
                                                       if row['Nb'] == n_mps
                                                            and row['Ne'] == int(num)
                                                            and row['Nl'] == 0
                                                            and repeat_from_Ns <= row['Ns'] < sub_technique['Ns']]


                                for Nsl in range(Nsl_max):
                                    for row in repeated_techniques:
                                        #row['Nsl'] = Nsl
                                        row = copy.deepcopy(row)
                                        row['Ns_li'] = get_current_Ns_li_max() + 1
                                        dict_techniques_batch.append(row)
                                continue  # do not add Loop as technique

                        dict_techniques_batch.append({
                            'Nb': n_mps,  # number of batch (mps file)
                            'Ne': int(num),  # N technique
                            # 'Ns':sub_technique['Ns'],  # N sequence in MB, included in  **sub_technique
                            'Nl': 0,  # N loop, will increase if looped
                            # 'id_technique': id_technique,
                            #'Nsl': 0,  # always 0 only if looped within sequence see above
                            'name_batch': name_batch,
                            'name_technique_block': technique['technique'],
                            'name_technique': (sub_technique['ctrl_type']
                                               if 'ctrl_type' in sub_technique.keys() else technique['technique']),
                            'mpt_file': technique['mpt_file'],
                            't_start__timestamp': mpt_params['t_start__timestamp'],
                            'path_setting_file': mpt_params['path_setting_file'],
                            **sub_technique
                        })
                        # id_technique += 1
                elif technique["technique"] == 'LOOP':
                    for sub_technique in technique['params']:  # multiple loop definitions in one
                        for n_loop_rep in range(int(sub_technique['nt_times'])):  # multiple repitions of loop
                            # print(f'From {num} go to %s' %sub_technique['goto_Ne'] )
                            # print([params['Ne'] for params in dict_techniques_batch])

                            # get the maximum loop per technique (Ne)
                            for row in dict_techniques_batch:
                                if row['Ne'] not in dict_loops_per_Ne.keys():
                                    dict_loops_per_Ne[row['Ne']] = 0
                                elif row['Nl'] > dict_loops_per_Ne[row['Ne']]:
                                    dict_loops_per_Ne[row['Ne']] = row['Nl']

                            dict_techniques_batch_looped = []
                            for row in dict_techniques_batch:
                                # copy required otherwise modifcations of params will modify dict_techniques_batch
                                row = copy.deepcopy(row)
                                if sub_technique['goto_Ne'] <= row['Ne'] < int(num) \
                                        and row['Nl'] == 0:
                                    row['Nl'] = dict_loops_per_Ne[row['Ne']] + 1
                                    dict_techniques_batch_looped.append(row)
                                    #print(f'Loop Ne {row["Ne"]}, Ns_li {row["Ns_li"]} for Nl {row["Nl"]}')
                            dict_techniques_batch += dict_techniques_batch_looped

            dict_batches.append({
                'Nb': n_mps,
                'name_batch': name_batch,
                 'path_read': path,
                 'path_original': filename,
                 'n_linked_techniques': n_linked_techniques,
                 })
            dict_techniques += dict_techniques_batch



        new_exp_ec_batch = pd.DataFrame(dict_batches).assign(
            id_sample=id_sample).set_index(['id_sample', 'Nb', ])
        new_exp_ec = pd.DataFrame(dict_techniques).assign(id_sample=id_sample).set_index(
            ['id_sample', 'Nb', 'Nl', 'Ne', 'Ns_li', ]) #'Ns',
        new_data_ec = pd.concat(list_data).join(new_exp_ec.t_start__timestamp).assign(
                Timestamp=lambda df: df.t_start__timestamp + pd.to_timedelta(df['time/s'], unit='s'))

        new_exp_ec.loc[:, 'executed'] = False
        new_exp_ec.loc[
            lambda df: df.index.isin(new_data_ec.reset_index('id_data_ec').index.unique()),
            'executed'] = True

        # problem with imperfect loop and exp_ec read_out --> get exp_ec from data_ec groupby and create necessary columns

        # update t_start__timestamp in exp_ec
        new_exp_ec_from_data_ec = \
            new_data_ec.groupby(['id_sample', 'Nb', 'Nl', 'Ne', 'Ns_li'])[['t_start__timestamp']].first() \
                .rename(columns={'t_start__timestamp': 't_start__timestamp_old'}) \
                .loc[lambda df: ~df.index.isin(new_exp_ec.index)] \
                .join(new_exp_ec.groupby(['id_sample', 'Nb']).t_start__timestamp.first()) \
                [['t_start__timestamp']] \
                .assign(executed=True, added_from_data_ec=True)
        if len(new_exp_ec_from_data_ec.index) > 0:

            print(f'Problem with imperfect loop and exp_ec read_out, '
                  f'add {len(new_exp_ec_from_data_ec.index)} lines to exp_ec from data_ec (incomplete metadata)')

            new_exp_ec = pd.concat([
                new_exp_ec,
                new_exp_ec_from_data_ec
            ]).sort_index()

            # update t_start__timestamp in data_ec
            print(f'Update {len(new_data_ec.loc[lambda df: df.t_start__timestamp.isna(), "t_start__timestamp"].index)} '
                  f'lines in data_ec with missing timestamp')
            new_data_ec.loc[lambda df: df.t_start__timestamp.isna(), 't_start__timestamp'] = new_data_ec.loc[
                lambda df: df.t_start__timestamp.isna(), []].join(new_exp_ec.t_start__timestamp)
            new_data_ec.loc[lambda df: df.Timestamp.isna(), 'Timestamp'] = new_data_ec.loc[
                                                                               lambda df: df.Timestamp.isna(), :] \
                .assign(Timestamp=lambda df: pd.to_datetime(df.t_start__timestamp) + pd.to_timedelta(df['time/s'],
                                                                                                 unit='s')).Timestamp

        def concat_replace(old, new):
            if old is None:
                return new
            elif old.empty:
                return new
            other = old.loc[lambda df: df.index.get_level_values('id_sample') != id_sample]
            if len(other.index) == 0:
                return new
            return pd.concat([other, new])
        self.exp_ec_batch = concat_replace(
            old=self.exp_ec_batch,
            new=new_exp_ec_batch
        )
        self.exp_ec = concat_replace(
            old=self.exp_ec,
            new=new_exp_ec,
        )
        self.data_ec = concat_replace(
            old=self.data_ec,
            new=new_data_ec,
        )

        # display(self.exp_ec_batch)
        # display(self.exp_ec)
        # display(self.data_ec)