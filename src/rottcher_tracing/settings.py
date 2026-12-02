"""
Settings file to set path to the required data files
"""
import os
from pathlib import Path

BASE_PATH =  Path(r'C:\Users\Nico\Sciebo\Promotion\07_Vault\Projects\ESRF Ir in membrane\Publication\rottcher-tracing-2026\data') # Path(r'C:\Users\Nico\Sciebo\Promotion\07_Vault\Projects\ESRF Ir in membrane\Data\ESRF') #
#
#'C:\Users\n.roettcher\sciebo2\Promotion\07_Vault\Projects\ESRF Ir in membrane\Data\ESRF'
EXPORT_PATH = Path(r'C:\Users\Nico\Sciebo\Team High-Throughput Electrocatalysis\02_PhD_Students\Nico Röttcher\Publications\HTE12_IrinCCM\ifftex\figures')

ESRF_LIB_PATH = Path(__file__).parent

path_to_processed_data = BASE_PATH / 'PROCESSED_DATA'
path_to_raw_data = BASE_PATH / 'RAW_DATA'
path_to_cad_model = BASE_PATH / 'CAD_MODEL'  # store data_cross_section.npy
path_to_cad_model_file_stp = BASE_PATH / 'CAD_MODEL' / '20250503_inner_cell_Assembly.stp'  # CAD-Model of the measurement cell
path_to_gas_events_xlsx = BASE_PATH / 'GAS' / 'gas_events.xslx'  # excel file with events if changing gas input
path_to_temp_data = BASE_PATH / 'TEMPERATURE'  # with X1, X3, ... folders
path_to_ec_data = BASE_PATH / 'ELECTROCHEMISTRY'  # with X1, X3, ... folders
path_to_pkl_data = BASE_PATH / 'PROCESSED_DATA' / 'translated_csv_data'
path_to_sample_origin_position_json = BASE_PATH / 'SAMPLE_INFO' / 'sample_origin_position.json'
path_to_waxs_literature = BASE_PATH / 'LITERATURE_DATA' / 'waxs_diffractogram'

path_to_h5_data_columns_xlsx = ESRF_LIB_PATH / 'h5_data_columns.xlsx'

timezone_measurements = 'Europe/Berlin'  # required for ec timestamp localization