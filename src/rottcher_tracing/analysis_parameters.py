"""
Parameters derived during the analysis of WAXS and XRF data to process raw data
Created in 2025
@author: Nico Röttcher
"""
import pandas as pd
from rottcher_tracing import tools
#cell_z_integrate_lims = [-0.05, -0.25]
cell_z_integrate_lims = [-0.089, -0.201]  # just for backwards compatibility
cell_z_integrate_lims_water = [-0.199, -0.251]  # just for backwards compatibility

dict_cell_z_integrate_lims = {
    '4_X3': {
        'CCL': [-0.089, -0.201],  #-0.01 considering float number
        'CCL+GDL': [-0.089, -0.251],  #-0.01 considering float number
        'CCL_shortlinescans': [-0.119, -0.201],  #-0.01 considering float number
        'PEM': [-0.01, -0.17],
        'GDL': [-0.199, -0.251], # for maps
        'all': [0.5, -0.5],
        'CCL_land_2': [-0.069, -0.151],  # this ignores the second "channel"-component peak, but by this same range length - channel/land more comparable - although background higher
        'CCL_channel_3':  [-0.119, -0.201],  # same as short line scans - to keep compatibility
        'GDL_land_2': [-0.219, -0.231],  # for integrated linescans
        'GDL_channel_3': [-0.219, -0.231],  # for integrated linescans
        #'PEM-CCL': [-0.129, -0.161],  # for integrated linescans
        'PEM center_land_2': [-0.04, -0.08],  # for integrated linescans
        'PEM center_channel_3': [-0.04, -0.12],  # for integrated linescans
    },
    '3_X5': {
        'CCL': [-0.119, -0.201],
        'PEM': [-0.01, -0.17],
        'GDL': [-0.189, -0.231],
        'all': [0.5, -0.5],
        'GDL_land_2': [-0.189, -0.211],  # for integrated linescans
        'GDL_channel_3': [-0.189, -0.211],  # for integrated linescans
        'PEM center_land_2': [-0.04, -0.1],  # for integrated linescans
        'PEM center_channel_3': [-0.04, -0.12],  # for integrated linescans
    },
}


def define_components(df_positions, include=None):
    if include is None:
        include = [
            'in_CCL', 'interface_CCL_GDL', 'interface_CCL_PEM', 'in_CCL_GDL','in_PEM',
            'in_CCL_range', 'in_GDL_range', 'in_land_channel_edge',
       ]

    if any([col in include for col in ['in_CCL', 'interface_CCL_GDL', 'interface_CCL_PEM']]):
        # CCL
        df_positions.loc[:, 'in_CCL'] = False

        # include intensity threshold
        df_positions.loc[lambda df: df['intensity_integrate_PtC_4.53'] > 0.15e7, 'in_CCL'] = True

        # exclude discarded
        df_positions.loc[lambda df: df['intensity_integrate_PtC_4.53_discard'] == 1, 'in_CCL'] = False

        # exclude z limit
        df_positions.loc[lambda df: df['cell_z_round__mm'] >= -0.05, 'in_CCL'] = False

        # exclude specific points
        # exclude ch2 above
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample')=='4_X3')
            & (df.cell_y_round__mm < -1.1)
            & (df.cell_z_round__mm > -0.14)
        ), 'in_CCL'] = False
        # exclude l2 below
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample')=='4_X3')
            & (df.cell_y_round__mm < -0.3)
            & (df.cell_y_round__mm > -1)
            & (df.cell_z_round__mm < -0.16)
        ), 'in_CCL'] = False
        # exclude ch3 above
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample')=='4_X3')
            & (df.cell_y_round__mm < 0.3)
            & (df.cell_y_round__mm > -0.1)
            & (df.cell_z_round__mm > -0.15)
        ), 'in_CCL'] = False
        # exclude ch4 above
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample')=='4_X3')
            & (df.cell_y_round__mm > 1.25)
            & (df.cell_z_round__mm > -0.155)
        ), 'in_CCL'] = False


        df_positions.loc[:, 'not_in_CCL'] = ~df_positions.in_CCL

    if 'interface_CCL_PEM' in include:
        # CCL-PEM interface
        df_positions.loc[:, 'interface_CCL_PEM'] = False
        df_positions.loc[lambda df:
                              df.id_position_z == df.join(
                                  df.loc[lambda df2: df2.in_CCL].groupby(
                                      ['id_sample', 'id_scan', 'id_position_y']).first().id_position_z.rename(
                                      'id_position_z_CCL_min'),
                                  on=['id_sample', 'id_scan', 'id_position_y']
                              ).id_position_z_CCL_min,
                              'interface_CCL_PEM'] = True
    if 'interface_CCL_GDL' in include:
        df_positions.loc[:, 'interface_CCL_GDL'] = False
        df_positions.loc[lambda df:
                              df.id_position_z == df.join(
                                  df.loc[lambda df2: df2.in_CCL].groupby(
                                      ['id_sample', 'id_scan', 'id_position_y']).last().id_position_z.rename(
                                      'id_position_z_CCL_min'),
                                  on=['id_sample', 'id_scan', 'id_position_y']
                              ).id_position_z_CCL_min,
                              'interface_CCL_GDL'] = True

    if 'in_CCL_GDL' in include:
        # CCL or GDL
        # .join(df_scans_all_meshes.att, how='inner')\ ## filter for only meshes
        df_positions.loc[:, 'in_CCL_GDL'] = False
        df_positions.loc[lambda df:
                              df.id_position_z >= df.join(
                                  df.loc[lambda df2: df2.in_CCL].groupby(
                                      ['id_sample', 'id_scan', 'id_position_y']).first().id_position_z.rename(
                                      'id_position_z_CCL_min'),
                                  on=['id_sample', 'id_scan', 'id_position_y']
                              ).id_position_z_CCL_min,
                              'in_CCL_GDL'] = True

        df_positions.loc[:, 'not_in_CCL_GDL'] = ~df_positions.in_CCL_GDL

    if 'in_PEM' in include:
        # PEM - difficult border between ACL and PEM,
        # unclear Ir signal in PEM from ACL or actual Ir in PEM?
        df_positions.loc[:, 'in_PEM'] = False
        df_positions.loc[lambda df: (
            (df.not_in_CCL_GDL)  # border to CCL
            & (df.cell_z_round__mm <= -0.05)  # border to ACL just straight value - this neglects tilt in ACL!
        ), 'in_PEM'] = True
        df_positions.loc[:, 'not_in_PEM'] = ~df_positions.in_PEM

        df_positions.loc[:, 'in_PEM_slice'] = False
        df_positions.loc[lambda df: (
            (df.cell_z_round__mm >= -0.10)  # border to CCL also straight line
            & (df.cell_z_round__mm <= -0.05)  # border to ACL jsut straight value - this neglects tilt in ACL!
        ), 'in_PEM_slice'] = True
        df_positions.loc[:, 'not_in_PEM_slice'] = ~df_positions.in_PEM_slice

    if 'in_CCL_range' in include:
        # CCL range - so far only for 4_X3
        df_positions.loc[:, 'in_CCL_range'] = False
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample') == '4_X3')
            & (df['cell_z_round__mm'] >= min(cell_z_integrate_lims))
            & (df['cell_z_round__mm'] <= max(cell_z_integrate_lims))
        ), 'in_CCL_range'] = True

    if 'in_GDL_range' in include:
        # GDL range - so far only for 4_X3
        df_positions.loc[:, 'in_GDL_range'] = False
        df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample') == '4_X3')
            & (df['cell_z_round__mm'] >= min(cell_z_integrate_lims_water))
            & (df['cell_z_round__mm'] <= max(cell_z_integrate_lims_water))
        ), 'in_GDL_range'] = True

    if 'in_land_channel_edge' in include:
        cell_y_integrate_lims = dict(
            channel_2=[-1.3, -1.6],
            edge_channel2land2=[-1.3, -0.9],
            land_2=[-0.9, -0.6],
            edge_land2channel3=[-0.6, -0.2],
            channel_3=[-0.2, 0.2],
            edge_channel3land3=[0.2, 0.6],
            land_3=[0.6, 0.9],
            edge_land3channel4=[0.9, 1.3],
            channel_4=[1.3, 1.6],
        )
        init = True
        for lcp, cell_y_integrate_lim in cell_y_integrate_lims.items():
            name_col = 'in_'+lcp.split('_')[0]+'_selected'
            if name_col not in df_positions.columns and not init:
                df_positions.loc[:, name_col] = False
                init = False
            df_positions.loc[lambda df: (
                (df.index.get_level_values('id_sample') == '4_X3')
                & (df['cell_y_round__mm'] >= min(cell_y_integrate_lim))
                & (df['cell_y_round__mm'] <= max(cell_y_integrate_lim))
            ), name_col] = True

    return df_positions

#fixed color for meshes
def define_meshes_color(self):
    """
        generates meshes_color based on tab20 colors
        use i
    """

    from esrf_lib import plot_templates
    df_scans_all_meshes = self.df_scans.loc[lambda df: (
            (df.title.str.contains('amesh'))
            # & (df.index.get_level_values('id_sample').isin(['3_X5', '4_X3']))
            & (~df.index.isin(exclude_meshes))
            & (df.end_reason == 'SUCCESS')
    )].copy()

    print('''meshes_color = pd.Series(\n    {''')
    for id_sample in df_scans_all_meshes.index.get_level_values('id_sample').unique():
        # print(id_sample)

        selector = (df_scans_all_meshes.index.get_level_values('id_sample') == id_sample)
        df_selected = df_scans_all_meshes.loc[lambda df: (
            (df.index.get_level_values('id_sample') == id_sample)
        )].copy()
        df_selected.loc[:, 'color'] = *plot_templates.tab20_colors[:len(df_selected.index)],
        print('        ' + f"{df_selected.color.to_dict()}".replace('), (', '),\n        (').strip('{}') + ',')
    print('''    },\n     name='color'\n)''')


meshes_color = pd.Series(
    {
        # set2_colors
        ('3_X5', 16): (0.4, 0.7607843137254902, 0.6470588235294118, 1.0), #(0.12156862745098039, 0.4666666666666667, 0.7058823529411765, 1.0),
        #('3_X5', 131): (0.6823529411764706, 0.7803921568627451, 0.9098039215686274, 1.0), # failed XRF
        ('3_X5', 135): (0.9882352941176471, 0.5529411764705883, 0.3843137254901961, 1.0),  # (1.0, 0.4980392156862745, 0.054901960784313725, 1.0),
        ('3_X5', 234): (0.5529411764705883, 0.6274509803921569, 0.796078431372549, 1.0),  # (1.0, 0.7333333333333333, 0.47058823529411764, 1.0),
        ('3_X5', 296): (0.9058823529411765, 0.5411764705882353, 0.7647058823529411, 1.0),  # (0.17254901960784313, 0.6274509803921569, 0.17254901960784313, 1.0),
        ('3_X5', 470): (0.6509803921568628, 0.8470588235294118, 0.32941176470588235, 1.0),  # (0.596078431372549, 0.8745098039215686, 0.5411764705882353, 1.0),
        # tab20_colors
        ('4_X3', 62): (0.12156862745098039, 0.4666666666666667, 0.7058823529411765, 1.0),  # RT, Gas Flow Off
        ('4_X3', 77): (0.6823529411764706, 0.7803921568627451, 0.9098039215686274, 1.0),  # RT, Cathode watered
        ('4_X3', 97): (1.0, 0.4980392156862745, 0.054901960784313725, 1.0),   # 60°C
        ('4_X3', 151): (1.0, 0.7333333333333333, 0.47058823529411764, 1.0),  # N2 on
        ('4_X3', 243): (0.17254901960784313, 0.6274509803921569, 0.17254901960784313, 1.0), # N2 off
        ('4_X3', 315): (0.596078431372549, 0.8745098039215686, 0.5411764705882353, 1.0), # H2N2 on
        ('4_X3', 370): (0.8392156862745098, 0.15294117647058825, 0.1568627450980392, 1.0),  # OER
        ('4_X3', 411): (1.0, 0.596078431372549, 0.5882352941176471, 1.0),  # OCP
        ('4_X3', 459): (0.5803921568627451, 0.403921568627451, 0.7411764705882353, 1.0),  # H2N2 off
        ('4_X3', 510): (0.7725490196078432, 0.6901960784313725, 0.8352941176470589, 1.0), # H2N2 on
        ('4_X3', 571): (0.5490196078431373, 0.33725490196078434, 0.29411764705882354, 1.0), # OER on
        ('4_X3', 705): (0.7686274509803922, 0.611764705882353, 0.5803921568627451, 1.0),  # OER on
        ('5_X7', 17): (0.12156862745098039, 0.4666666666666667, 0.7058823529411765, 1.0),
        ('5_X7', 19): (0.6823529411764706, 0.7803921568627451, 0.9098039215686274, 1.0),
        ('5_X7', 40): (1.0, 0.4980392156862745, 0.054901960784313725, 1.0),
        ('5_X7', 64): (1.0, 0.7333333333333333, 0.47058823529411764, 1.0),
        ('5_X7', 71): (0.17254901960784313, 0.6274509803921569, 0.17254901960784313, 1.0),
        ('5_X7', 106): (0.596078431372549, 0.8745098039215686, 0.5411764705882353, 1.0),
    },
     name='color'
)
meshes_color.rename_axis(['id_sample', 'id_scan'], inplace=True)

df_meshes_style = meshes_color.to_frame().groupby('id_sample').apply(lambda group: group.reset_index().drop(columns=['id_sample']))\
    .reset_index().rename(columns={'level_1':'id_map'})\
    .assign(
        id_map=lambda df: df.id_map+1,
        id_map_roman=lambda df: df.id_map.astype(int).apply(tools.apply_toRoman)
    )\
    .set_index(['id_sample', 'id_scan'])

dict_interfaces_CCL = {
    '4_X3': {
        'cell_y__mm': [-1.58,
             -1.53, -1.43, -1.33, -1.23, -1.13, -1.03, #ch2
             -0.93, -0.83, -0.73, -0.63, -0.53, -0.43, -0.33, #l2
             -0.23, -0.13, -0.03,  0.07,  0.17, 0.27,  0.37, #ch3
             0.47,  0.57,  0.67,  0.77,  0.87,  0.97,  1.07, 1.17, # l3
             1.27,  1.37,  1.47,  1.57, #ch4
            1.62,],
        'cell_z_interface_CCL_PEM__mm': [-0.15,
            -0.15, -0.15, -0.15, -0.15, -0.145, -0.12,
            -0.098 , -0.09, -0.088, -0.088, -0.09, -0.098, -0.12,
            -0.14, -0.155, -0.16, -0.16, -0.16, -0.158, -0.145,
            -0.12, -0.107, -0.105, -0.105, -0.108, -0.115, -0.13, -0.155,
            -0.168, -0.17, -0.17, -0.17,
            -0.17],
        'cell_z_interface_CCL_GDL__mm': [-0.19,
            -0.19, -0.19, -0.19, -0.19, -0.188, -0.175,
            -0.15, -0.138, -0.135,  -0.137, -0.142, -0.16, -0.193,
            -0.199, -0.2 , -0.2, -0.2 , -0.2 , -0.198 , -0.19,
            -0.175, -0.16, -0.155, -0.155, -0.16, -0.17, -0.185, -0.2,
            -0.208 , -0.21 , -0.21 , -0.21 ,
            -0.21],
    },
    '3_X5': {
        'cell_y__mm': [-1.71,
            -1.66, -1.56, -1.46, -1.36, -1.26, -1.16,  # ch2
            -1.06, -0.96, -0.86, -0.76, -0.66, -0.56, -0.46,  # l2
            -0.36, -0.26, -0.16, -0.06,  0.04, 0.14,  # ch3
            0.24,  0.34,  0.44,  0.54,  0.64, 0.74,  # l3
            0.84,  0.94, 1.04,  1.14,  1.24,  1.34,  1.44,  # ch4
        1.49],
        'cell_z_interface_CCL_PEM__mm': [-0.14,
            -0.14, -0.14, -0.14, -0.14, -0.135, -0.125,
            -0.118, -0.115, -0.115, -0.115, -0.115, -0.118, -0.128,
            -0.142, -0.155, -0.158, -0.155, -0.155, -0.152,
            -0.145, -0.139, -0.136, -0.134, -0.134, -0.136, -0.139,
            -0.145, -0.152, -0.158, -0.162, -0.162, -0.162,
        -0.162],
        'cell_z_interface_CCL_GDL__mm': [-0.18,
            -0.18, -0.18, -0.18, -0.18, -0.175, -0.168,
            -0.16, -0.157, -0.155, -0.155, -0.16, -0.172, -0.182,
            -0.192, -0.192, -0.192, -0.192, -0.192, -0.190,
            -0.185, -0.180, -0.178, -0.178, -0.178, -0.178, -0.180,
            -0.185, -0.190, -0.198, -0.20, -0.20, -0.20,
            -0.20
        ],
    },
}

df_interfaces_CCL = pd.DataFrame.from_dict(dict_interfaces_CCL)\
    .transpose()\
    .reset_index().rename(columns={'index': 'id_sample'})\
    .explode(['cell_y__mm', 'cell_z_interface_CCL_PEM__mm', 'cell_z_interface_CCL_GDL__mm'], ignore_index=True)\
    .set_index('id_sample')

cell_z_land_width__mm = 0.5
cell_z_lands_x0__mm = [-1, 0.5]

series_t_abs_expend__min = pd.Series({
    '3_X5': 615.0,  # manually change to include map '2025-05-10 17:34:43.103796+02:00',
    '4_X3': 868.0,
})

series_t_abs0__timestamp = pd.to_datetime(pd.Series(
    {
        '1_X1': '2025-05-09 23:28:46.657641+02:00',
        '3_X5': '2025-05-10 15:34:43.103796+02:00',  # manually change to include map '2025-05-10 17:34:43.103796+02:00',
        '4_X3': '2025-05-11 11:25:24.483141+02:00',
        '5_X7': '2025-05-12 04:52:34.639322+02:00'
    },
    name='t_abs0__timestamp'
))
series_t_abs0__timestamp.rename_axis(['id_sample',], inplace=True)
"""# old
    id_scan_first = min(sum(df_linescans_selected.id_scan.values, []))
    t_linescan_0__timestamp = self.df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample') == id_sample)
            & (df.index.get_level_values('id_scan') == id_scan_first)
    ), 'Timestamp'].min()
"""
# get this from
def define_series_t_abs0__timestamp(
    linescans_min_rep=10
):
    from esrf_lib import plot_templates
    self, df_linescans = plot_templates.linescans_prepare_data(print_scans_aggregation_report=True)
    df_linescans_selected = df_linescans.loc[lambda df: (
        (df.count_scans > linescans_min_rep)
    )].copy()

    dict_t_abs0__timestamp = {}
    for id_sample in df_linescans.index.get_level_values('id_sample').unique():
        df_linescans_sample = df_linescans_selected.loc[
            lambda df: df.index.get_level_values('id_sample') == id_sample].copy()

        id_scan_first = min(sum(df_linescans_sample.id_scan.values, []))

        dict_t_abs0__timestamp[id_sample] = str(self.df_positions.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan') == id_scan_first)
        ), 'Timestamp'].min())
    print(dict_t_abs0__timestamp)

exclude_meshes = [
    #(id_sample, id_scan,),
    ('3_X5', 10),  # interrupted but somehow not recorded as USER ABORT
    ('3_X5', 131),  # XRF detector deactivated
]

# studied envChange - id_scan assignment
df_assign_id_scan__envChange = pd.DataFrame.from_dict(
    {
#('1_X1', 0): {'an': 'WaterStill?', 'ca': 'air', 'T': 'RT', 'ec': 'OCP', 'stab': None},
#('1_X1', 13): {'an': 'WaterStill', 'ca': 'air', 'T': '60', 'ec': 'OCP', 'stab': None},
('1_X1', 17): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP/CV', 'stab': None},
('1_X1', 57): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': '1A', 'stab': None},
('1_X1', 91): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': '2A', 'stab': None},
('1_X1', 127): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP/CV', 'stab': None},
        ('3_X5', 16): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': None},
        ('3_X5', 24): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'CV', 'stab': None},
        ('3_X5', 30): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 35},
        ('3_X5', 45): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'ramp_up_0_1A', 'stab': None},
        ('3_X5', 56): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': '1A', 'stab': 136},
        ('3_X5', 155): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'ramp_up_0_2A', 'stab': None},
        ('3_X5', 178): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': '2A', 'stab': 247},
        #('3_X5', 259): {'an': 'WaterFlow', 'ca': 'H2N2off', 'T': '60', 'ec': '2A', 'stab': None},
        ('3_X5', 261): {'an': 'WaterFlow', 'ca': 'H2N2off', 'T': '60', 'ec': 'OCP', 'stab': 291},
        ('3_X5', 300): {'an': 'WaterFlow', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 322},
        ('3_X5', 324): {'an': 'WaterFlow', 'ca': 'H2N2off', 'T': '60', 'ec': 'OCP', 'stab': None},
        ('3_X5', 334): {'an': 'WaterFlow', 'ca': 'N2on', 'T': '60', 'ec': 'OCP', 'stab': 366},
        ('3_X5', 371): {'an': 'WaterFlow', 'ca': 'N2off', 'T': '60', 'ec': 'OCP', 'stab': 393},
        ('3_X5', 397): {'an': 'WaterFlow', 'ca': 'N2on', 'T': '60', 'ec': 'OCP', 'stab': 429},
        ('3_X5', 434): {'an': 'WaterFlow', 'ca': 'H2on', 'T': '60', 'ec': '2A', 'stab': 471},
        ('4_X3', 57): {'an': 'WaterStill', 'ca': 'Air0', 'T': 'RT', 'ec': 'OCP', 'stab': None},
        ('4_X3', 63): {'an': 'WaterStill', 'ca': 'WaterStill', 'T': 'RT', 'ec': 'OCP', 'stab': 78},  # WAXS failed for 63/64/65? --> still with old 3_X4 z-positions (I guess)
        #('4_X3', 80): {'an': 'WaterStill', 'ca': 'WaterStill', 'T': 'heatup', 'ec': 'OCP', 'stab': 98},
        ('4_X3', 80): {'an': 'WaterStill', 'ca': 'WaterStill', 'T': '60', 'ec': 'OCP', 'stab': 102},
        ('4_X3', 106): {'an': 'WaterStill', 'ca': 'N2on', 'T': '60', 'ec': 'OCP', 'stab': 168},
        ('4_X3', 173): {'an': 'WaterStill', 'ca': 'N2off', 'T': '60', 'ec': 'OCP', 'stab': 236},  # gas off channel efect shortlinescans
        ('4_X3', 258): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 310},  # gas on channel efect shortlinescans
        ('4_X3', 320): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'CV', 'stab': None}, # changes due to CV?
        ('4_X3', 324): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 328},
        #('4_X3', 334): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'ramp_up_0_2A', 'stab': None},
        #('4_X3', 352)
        ('4_X3', 334): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': '2A', 'stab': 376},
        ('4_X3', 381): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 406},
        ('4_X3', 420): {'an': 'WaterStill', 'ca': 'H2N2off', 'T': '60', 'ec': 'OCP', 'stab': 454},
        ('4_X3', 468): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'OCP', 'stab': 508},  # difference before/after map?
        ('4_X3', 515): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'ramp_up_0_3A', 'stab': None},
        ('4_X3', 542): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': '3A', 'stab': 566},  # difference before/after map?
        ('4_X3', 576): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'ASTlongOCP', 'stab': None},
        ('4_X3', 582): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'ASTshortOCP', 'stab': 614},
        ('4_X3', 618): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': 'ASTpotctrl', 'stab': None},
        ('4_X3', 621): {'an': 'WaterStill', 'ca': 'H2N2on', 'T': '60', 'ec': '3A', 'stab': 680}  # WAXS failed for 697/698?
    },
    orient='index')
df_assign_id_scan__envChange.index.names = ['id_sample', 'id_scan_change']

# Land channel definition for 20250503_inner_cell_Assembly.stp as defined in settings.py
# from left to right in beam direction in cell_y__m with name: [min, max]
dict_land_channel = {  # use pd.cut(series, bins, labels,...)
    'labels': ['channel_1', 'land_1', 'channel_2', 'land_2', 'channel_3', 'land_3', 'channel_4', 'land_4', 'channel_5'],
    'bins': [-3.5, -2.5, -2, -1, -0.5, 0.5, 1, 2, 2.5, 3.5]
}
"""
example for land_channel__percentage


# Create a DataFrame from limits for easy lookup
# limits is the dictionary below
limits_df = pd.DataFrame.from_dict(limits, orient='index', columns=['low', 'high'])

# Merge with original df using 'category'
df = df.merge(limits_df, left_on='category', right_index=True, how='left')

# Compute relative position (0 = at bin start, 1 = at bin end)
df['relative_pos'] = (df['value'] - df['low']) / (df['high'] - df['low'])
"""

""" old version for looping - but slow
{
    'channel_1': [-3.5, -2.5],
    'land_1': [-2.5, -2],
    'channel_2': [-2, -1],
    'land_2': [-1, -0.5],
    'channel_3': [-0.5, 0.5],
    'land_3': [0.5, 1],
    'channel_4': [1, 2],
    'land_4': [2, 2.5],
    'channel_5': [2.5, 3.5],
}
"""
# parameter on how to integrate the waxs peaks
dict_waxs_peak_integration = {
    'Ti_4.25': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [4.15, 4.35],  # 4.20
        'n_points_bkg': 10
    },
    'IrB_3.26': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [3.10, 3.45],
        'n_points_bkg': 10,
        'discard': {
            'Pt_3.22': {
                'x_ybkgmax_lower': 3.23,  # still not optimal --> doesnt remove all PtCL points
                'message': 'Discarded due to Pt 3.22 peak'
            },
        },
    },  # 3.26
    #'Nafion_1.18': {
    'Pt_3.21': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [3.01, 3.32],
        'n_points_bkg': 10,
        #'discard': {
        #    'Pt_3.22': {
         ##       'x_ybkgmax_lower': 3.23,  # still not optimal --> doesnt remove all PtCL points
         #       'message': 'Discarded due to Pt 3.22 peak'
          #  },
        #},
    },  # 3.26
    'Nafion_1.18': {
        'integration_procedure': 'part_range_bkg_range_min',
        'bkg_range_min': [0.3, 0.8],
        'n_points_bkg': 10,
       'peak_part_range': [0.8, 1.2],
        'peak_display_range': [0.4, 1.5],
    },
    'PtC_4.53': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [4.25, 4.77],  # 4.76 a bit cut off,  4.26 - better but conflicts with IrB peak  # peak ~4.53
        'n_points_bkg': 10,
        'n_points_bkg_find_min': 40,  # allows for larger peak range, in case peak borders are shifting
        'discard': {
            'Ti_4.71_Ir_4.62': { # still too much removed in membrane close to PtCL
                'x_ymax_greater': 4.50,  # 4.60
                # Ir peak ~4.58, but far below half peak intensity at 4.50, peak intensity
                'relative_height_exp_peak_pos': {
                    'x_exp_peak_pos': 4.50,
                    'atleast_relative_to_ycorr_max': 0.2,
                    'bkg_std_default': 2e6,
                    'to_apply_peak_height_atleast_std_bkg': 8,  # to apply this rule, ycorrmax must be at least 3*bkg std to be considered as peak
                },
                'message': 'Discarded due to Ti_4.71_Ir_4.62 peaks'
            },
        },
    },
    'Graphite_1.85': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [1.62, 2],  # [1.66, 1.98] , without bkg_find_min, underestimation of high peaks but reasonable for low peaks
        # [1.63, 2.005]  # underestimation low peaks - with this background line too high due to peaks from PEEK
        'n_points_bkg': 10,
        'n_points_bkg_find_min': 40,
    },
    'PTFE_1.27': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [1.19, 1.32],  # [1.21, 1.33] , without bkg_find_min,
        'n_points_bkg': 2,
        'n_points_bkg_find_min': 15,
    },
    'Water_2.1': {
        'integration_procedure': 'no_bkg',
        'peak_range': [2.08, 2.15],
    },
    'Water_2.3': {  # already at beginning of Nafion peak
        'integration_procedure': 'no_bkg',
        'peak_range': [2.24, 2.39],
    },
}

dict_waxs_peak_ident = {
    'unknown': [
        3.16,  # '2_X4'/'2.1' only position 19 - artifact? cell_z__mm_ignore_nai  = -0.06799800000000111
        3.409,  # '2_X4'/'1.1' only position 20 - artifact? cell_z__mm_ignore_nai  = -0.10199900000000106
        4.113,  # '2_X4'/'1.1' only position 18 - artifact? cell_z__mm_ignore_nai  = -0.08598500000000087
    ],
    'Ti': [  # beautiful peak separation in FF channels as in 10.1016/j.jpowsour.2023.232754
        2.45,
        2.68,
        2.80,  # main, overlap with Ir
        3.64,
        4.25,  # best to integrate
        4.71,
        4.91,
        5.03,
        5.10,
        5.34,  # overlap with Ir
        5.60,  # overlap with Ir
        5.91,
        6.35,
        6.50,  # overlap with Ir
        6.64,
        6.85,
        7.04,  # overlap with Ir 7.14
        7.15,  # overlap with Ir 7.14
        7.28,  # overlap with Ir 7.31
        7.37,  # overlap with Ir 7.31
        7.65,
        7.85,
    ],
    'IrB': [
        2.83,  # half-overlap with Ti 2.80 - peak height could be read out
        3.26,  # best - need background correction for broad PEM/water
        4.62,  # okay, close to with Ti 4.71
        5.43,  # half-overlap with Ti 5.34
        5.66,  # half-overlap with Ti  5.60
        7.14,  # overlap with Ti
        7.31,  # overlap with Ti
        8.00,  # overlap with Ti
        8.51,  # no lit data
    ],
    'Nafion': [
        [0.55, 1.18, 1.70],  # left, center, right
        [1.7, 2.74, 4.2],  # left, center, right - less intense - water? compare 10.26434/chemrxiv-2023-g39tj
        [4.2, 5, 8],  # very weak
    ],
    'Pt': [
        2.77,  # masked by water
        3.21,
        4.53,  # best but overlap with Ir
        5.32,
        5.55,
        6.99,
        7.17,
        7.85
    ],  # lower intensity in general compared to Ir --> general or just nt hit perfectly?y
    'Graphite': [
        1.85,  # best
        2.21,  # no lit - is it graphite?
        2.95, 3.09,  # different intensity than in lit
        3.72,  # lit 3.74
        5.11, 5.44, 5.54, 5.62,  # different intensity than in lit
        # 6.33, # not observed
        # 7.59, # not observed
    ],
    'PEEK': [
        1.33,
        1.47,
        1.60,
        2.02,
        3.28
    ],
    'PTFE': [
        1.27,  # '3_X5'/'8.1' in TiPTL, mid membrane/around PtCL
        # 2_X4'/'1.1'-'4.1' in soaked membrane at membrane edges, minimum in mid membrane
        # peak separation --> doublet
    ],  # not found yet
    'air in FF': [[2.15, 2.35],  # '3_X5'/'10.1' broad peak
                  ]
}

dict_xrf_peak_integration = {
    # peaks optimized with 3_X5 132/133 with Ir64 max 2*10^10 --> check for higher
    'Ir63': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [62.0, 64.5],  # [62.0, 64.1] without bkg_find_min ,Pauline: [61.8, 63.98] [3090, 3199],
        'n_points_bkg': 10,
        'n_points_bkg_find_min': 40,
    },
    'Ir64': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [63.5, 66.5],  # [63.9, 65.7], without bkg_find_min;  65.8 would also work... Pauline: [64.0, 65.88],  # [3200, 3294],
        'n_points_bkg': 10,
        'n_points_bkg_find_min': 40,
    },
    'Ir73': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [71.5, 75.3],  # [72.1, 74.58], without bkg_find_min; Pauline: [71.5, 74.58][3575, 3729],
        # left limit problem mix with other peak, at low Ir, background minimum left of peak more shifted to right
        # further optimization with bkg_left_min kind of algorithm
        # or: edge of peak scales with peak height (same for right side)
        'n_points_bkg': 10,
        'n_points_bkg_find_min': 40,
    },
    # 'Ir63Ir64_2G': {
    #    'integration_procedure': 'gaussian_fit',
    #    'gaussian_center': [63.26, 64.89],  # problem peak shifts with intensity
    # },
    'xx24': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [23, 25.5],
        'n_points_bkg': 30
        # 'y_bkg': 0,  # intensity so low - baseline
    },
    'xx27': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [26, 28.8],
        'n_points_bkg': 30
        # 'y_bkg': 0,
    },
    'xx76': {
        'integration_procedure': 'range_bkg_left_right',
        'peak_range': [74.6, 76.6],
        'n_points_bkg': 10
    },
    'Compton68': {
        'integration_procedure': 'part_range_bkg_range_min',
        'bkg_range_min': [70.0, 72],
        'n_points_bkg': 10,
        'peak_part_range': [66.5, 70],
        'peak_display_range': [52, 80],

        #'integration_procedure': 'range_bkg_left_right',
        #'peak_range': [65.8, 71.8],
        #'n_points_bkg': 10,
        ## problem with ir64 at high intensities --> negative due to overestimated background
        #'n_points_bkg_find_min': 60,  # searches for min, avoid bkg overestimation due to beighbouring peaks
    },
}

dict_xrf_peak_ident = {
    'Ir': {
        'Ir63': {},
        'Ir64': {},  # heighest intensity
        'Ir73': {},
    },
    'xx': {
        'xx24': {},  # scales with Ir64 ( xx24__vs__Ir64_color_material ) but different slope with different sample
        'xx27': {},  # scales with Ir64 ( xx27__vs__Ir64_color_material ) but different slope with different sample
        'xx76': {},  # scales with Ir64 ( xx76__vs__Ir64_color_material ) independent on sample
    },
    'Compton': {
        'Compton68': {},
        # rather negative correlation with Ir64 ( Compton68__vs__Ir64_color_material ) but dependence on sample
        # negative values come from overestimation of baseline! --> this is apparently different from sample to sample?
    },
}
