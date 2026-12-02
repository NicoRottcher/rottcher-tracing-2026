"""
Scripts for plotting templates
Created in 2025
@author: Nico Röttcher
"""
import matplotlib.axes
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.transforms as transforms
#from matplotlib import colors
import matplotlib.colors as mcolors
import matplotlib as mpl
from matplotlib.legend_handler import HandlerBase, HandlerLine2D

from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import numpy as np
import pandas as pd
from pathlib import Path
from ipywidgets import *
from IPython.display import clear_output

import cmcrameri.cm as cmc
import warnings
import string
import copy
from datetime import datetime
from typing import (
    Any,
    Dict,
    Optional,
    Union,
    List,
)
import scipy.integrate
#import esrf_data
#import cell_beam_crossing

from rottcher_tracing import analysis_parameters, tools
from rottcher_tracing.config import load_paths
from rottcher_tracing.processing import esrf_data, cell_beam_crossing
from rottcher_tracing.plotting import  plot
"""
from matplotlib import cm
for n in range(20):
    print(cm.tab20(n), )#end=', ')
"""
paths = load_paths()
label_q_per_angstrom = r'$q$ / $\mathring{\mathrm{A}}^{-1}$'


def label_intensity(
        col: Optional[str] = None,
        dq_dE: bool = False,
        dz: bool = False,
        dy: bool = False,
        au: bool = False,
        delta: bool = False,
        nlines: int = 1
):
    name = 'intensity'
    quantity = r'$\mathrm{%s}$' %name
    unit = ''

    #dq_dE = False  # too confusing especially for combined plots ith dq|E
    if dq_dE:
        if isinstance(col, list):
            which_waxs_xrf = list(set([esrf_data.which_waxs_xrf_from_column(item) for item in col]))
            if len(which_waxs_xrf) > 1:
                which_waxs_xrf = 'both'
            else:
                which_waxs_xrf = which_waxs_xrf[0]
        else:
            which_waxs_xrf = esrf_data.which_waxs_xrf_from_column(col)
        if which_waxs_xrf == 'waxs':
            quantity = r'$\int \mathrm{%s}$ d$q$' %name
        elif which_waxs_xrf == 'xrf':
            quantity = r'$\int \mathrm{%s}$ d$E$' %name
        elif which_waxs_xrf == 'both':
            quantity = r'$\int \mathrm{%s}$ d$q$|$E$' %name
    else:
        quantity = f'$ {quantity.lstrip("$")}'

    if dz:
        quantity = rf'$\int{quantity.lstrip("$")} d$z$'
    if dy:
        quantity = rf'$\int{quantity.lstrip("$")} d$y$'
    if au:
        unit = ' / a.u.'

    if delta:
        quantity = quantity.replace(r'\mathrm', r'\Delta\mathrm')

    label = f'{quantity}{unit}'
    if nlines == 2:
        label = quantity.replace(name+"}$ ", name+"}$\n") + unit

    #print(label)
    return label


def label_element(
        col,
        add_xrf_waxs: bool = True,
        at_position: Optional[str] = None,
):
    element = esrf_data.element_name_from_column(col)
    which_xrf_waxs = esrf_data.which_waxs_xrf_from_column(col)

    label = ''
    if add_xrf_waxs and which_xrf_waxs is not None:
        label += f'{which_xrf_waxs.upper()}: '
    label += element
    if at_position is not None:
        label += f'@{at_position}'
    return label

label_intensity_au = 'intensity / a.u.'
label_int_intensity_dz_au = r'$\int \mathrm{intensity}$ d$z$ / a.u.'
label_2int_intensity_dzdy_au = r'$\int\int \mathrm{intensity}$ d$z$d$y$ / a.u.'
label_y_cell__mm = r'$y_\mathrm{cell}$ / mm'
label_z_cell__mm = r'$z_\mathrm{cell}$ / mm'
label_z_cell_max__mm = r'$z_\mathrm{cell, max}$ / mm'
label_cathode_gas_flow = r'$q_\mathrm{v,cathode}$ / mL min$^{-1}$'
label_ec_cur = r'j$_\mathrm{geo}$ / A cm$^{-2}$'

df_gas_style = pd.DataFrame.from_dict({
    'air': [
        (0.6509803921568628, 0.8470588235294118, 0.32941176470588235, 1.0), #Set2_5 'tab:blue',
        'Air'],
    'water': [
        (0.5529411764705883, 0.6274509803921569, 0.796078431372549, 1.0),  # Set2_3 'tab:blue',
        'H$_2$O'],
    'N2': [
        (0.4, 0.7607843137254902, 0.6470588235294118, 1.0), #Set2_1 'tab:cyan',
        'N$_2$'],
    'H2N2': [
        (0.9882352941176471, 0.5529411764705883, 0.3843137254901961, 1.0), # Set2_3 'tab:red',
        '5% H$_2$ in N$_2$'],
    np.nan: ['tab:grey', 'None'],
}, orient='index', columns=['color', 'gas_label'])

color_PTL = '#a8a8a8ff'
color_ACL = '#dfac43'  # '#005b82'
color_PEM = '#69b270'  # '#009A3D'
color_CCL = '#1aa7a9'  #'#DFAC43'
color_GDL = '#3e3e3e'  #'#5C5C5C'  #'#262626'
color_map_interfaces = 'cyan'  # '#5C5C5C'  #
color_map_selection = '#E81B5F' #'tab:orange'
color_land = '#777777'  # '#AEAEAE' #'(0.7, 0.7, 0.9)
color_channel = '#e9f2f3'  # 'white'
gs_space_map_label_outer_landchannel = 0.14
gs_space_map_label_outer_components = 0.18
EC_cur_color = 'tab:blue'
# plot.get_colormap('tab20', 20)
tab20_colors = [
    (0.12156862745098039, 0.4666666666666667, 0.7058823529411765, 1.0),
    (0.6823529411764706, 0.7803921568627451, 0.9098039215686274, 1.0),
    (1.0, 0.4980392156862745, 0.054901960784313725, 1.0),
    (1.0, 0.7333333333333333, 0.47058823529411764, 1.0),
    (0.17254901960784313, 0.6274509803921569, 0.17254901960784313, 1.0),
    (0.596078431372549, 0.8745098039215686, 0.5411764705882353, 1.0),
    (0.8392156862745098, 0.15294117647058825, 0.1568627450980392, 1.0),
    (1.0, 0.596078431372549, 0.5882352941176471, 1.0),
    (0.5803921568627451, 0.403921568627451, 0.7411764705882353, 1.0),
    (0.7725490196078432, 0.6901960784313725, 0.8352941176470589, 1.0),
    (0.5490196078431373, 0.33725490196078434, 0.29411764705882354, 1.0),
    (0.7686274509803922, 0.611764705882353, 0.5803921568627451, 1.0),
    (0.8901960784313725, 0.4666666666666667, 0.7607843137254902, 1.0),
    (0.9686274509803922, 0.7137254901960784, 0.8235294117647058, 1.0),
    (0.4980392156862745, 0.4980392156862745, 0.4980392156862745, 1.0),
    (0.7803921568627451, 0.7803921568627451, 0.7803921568627451, 1.0),
    (0.7372549019607844, 0.7411764705882353, 0.13333333333333333, 1.0),
    (0.8588235294117647, 0.8588235294117647, 0.5529411764705883, 1.0),
    (0.09019607843137255, 0.7450980392156863, 0.8117647058823529, 1.0),
    (0.6196078431372549, 0.8549019607843137, 0.8980392156862745, 1.0),
]

# plot.get_colormap('Set2', 8)
Set2_colors = [
    (0.4, 0.7607843137254902, 0.6470588235294118, 1.0),
    (0.9882352941176471, 0.5529411764705883, 0.3843137254901961, 1.0),
    (0.5529411764705883, 0.6274509803921569, 0.796078431372549, 1.0),
    (0.9058823529411765, 0.5411764705882353, 0.7647058823529411, 1.0),
    (0.6509803921568628, 0.8470588235294118, 0.32941176470588235, 1.0),
    (1.0, 0.8509803921568627, 0.1843137254901961, 1.0),
    (0.8980392156862745, 0.7686274509803922, 0.5803921568627451, 1.0),
    (0.7019607843137254, 0.7019607843137254, 0.7019607843137254, 1.0)
]


def export_and_set_title(
        title: str,
        fig,
        set_title: bool = True,
        export_plot: bool = False,
        export_format: Union[str, list] = 'svg',
        export_folder: str = '.',
        prepend_date: bool = False,
        fig_number: Optional[str] = None,
        dated_copy: bool = True
):
    title = title.rstrip('_')  # id title_add='_' remove unnecessary '_'
    if fig_number is not None:
        title = f'fig{fig_number}_{title}'
        export_folder = paths.figures / (r'fig%s' %str(fig_number))
        # r'.\10_paper_figures\git_figures\fig%s' %str(fig_number)
        if not Path(export_folder).is_dir():
            Path(export_folder).mkdir()
        if dated_copy and not prepend_date:
            export_and_set_title(
                title=title,
                fig=fig,
                set_title=set_title,
                export_plot=export_plot,
                export_format=export_format,
                export_folder=export_folder,
                prepend_date=True,
                fig_number=None,
                dated_copy=False,
            )
            export_format = 'pdf'
    if prepend_date:
        title = f'{datetime.today().strftime("%Y%m%d")}_{title}'

    print(title)
    if set_title:
        cut_at_len = 50
        title_print = '\n'.join([title[n * cut_at_len:(n + 1) * cut_at_len]
                                 for n in range(int(len(title) / cut_at_len) + 1)])
        fig.suptitle(title_print, fontsize=6)
    if export_plot:
        if isinstance(export_format, str):
            export_format = [export_format]
        for f in export_format:
            fig.savefig(f'{export_folder}/{title}.{f}')
            print(f'Saved as {export_folder}/{title}.{f}')


def add_plot_label(
        ax,
        n_plot_label,
        x_offset=None,#-0.11,
        y_offset=None,#0.,
        outside_ax=True,
):
    """
    if outside_ax:
        x_offset=-0.11,
        y_offset=0.,
    else:
        x_offset = 0.04
        y_offset = -0.05
    """

    if outside_ax:
        if x_offset is None:
            x_offset = -0.11
        if y_offset is None:
            y_offset = 0.
        # print(n_plot_label, x_offset)
        bbox = ax.get_position()
        ax.get_figure().text(bbox.x0 + x_offset,
                 bbox.y1 + y_offset,
                 list(string.ascii_uppercase)[n_plot_label],
                 ha='left',
                 va='top',
                 fontsize=11,
                 #fontweight='bold'
                 )
    else:
        if x_offset is None:
            x_offset = 0.04
        if y_offset is None:
            y_offset = -0.05
        ax.text(
            0+x_offset,
            1+y_offset,
            list(string.ascii_uppercase)[n_plot_label],
            ha='left',
            va='top',
            fontsize=11,
            transform=ax.transAxes,
            # fontweight='bold'
        )
    return n_plot_label + 1


def plot_mesh_maps_label_text(
        ax,
        add_text_labels: Optional[list] = None,
        element: Optional[str] = None,
        which_waxs_xrf: Optional[str] = None,
        time: Optional[float] = None,
        id_sample: Optional[str] = None,
        id_scan: Optional[str] = None,
        interface_which='individual',
        self=None,
        connection_lines_to_rect: Optional[matplotlib.patches.Rectangle] = None,
        connection_lines_to_rects_ax: Optional[matplotlib.axes.Axes] = None,
        connection_lines_to_rects_transform: str = 'data, axes',
):
    if add_text_labels is None:
        add_text_labels = [
            'element',
            #'time_bar_top', 'time_bar_bottom', #'time',
            #'land',
            #'components',
            'interfaces']
    #print(add_text_labels)
    transAxes_x0_offset = 0.02
    transAxes_y0_offset = 0.03
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    x0_offset_nobbox = xlim[0] + (xlim[1] - xlim[0]) * transAxes_x0_offset * 1
    x0_offset = xlim[0] + (xlim[1] - xlim[0]) * transAxes_x0_offset * 2
    x1_offset = xlim[1] - (xlim[1] - xlim[0]) * transAxes_x0_offset * 2
    y1_offset = ylim[1] - (ylim[1] - ylim[0]) * transAxes_y0_offset * 2

    # transform=ax.transAxes,
    if 'element' in add_text_labels:
        if which_waxs_xrf == 'waxs':
            element_label = f'WAXS: {element}'
        elif which_waxs_xrf == 'xrf':
            element_label = f'XRF: {element}'
        else:
            element_label = element
        ax.text(
            x0_offset, y1_offset, element_label, va='top', ha='left',
            color='black',  #'white',  #
            fontsize=10,
            bbox=dict(
                boxstyle='Square',
                facecolor='white',
                linewidth=0,
                alpha=0.6,
                pad=0.1,
            ),
            zorder=200,
        )

    if 'time' in add_text_labels:
        ax.text(
            x1_offset, y1_offset, f'{int(time)} min', va='top', ha='right', color='white', fontsize=12,
            bbox=dict(
                facecolor=(0.8,0.8,0.8,0.5),#'grey',
                edgecolor=analysis_parameters.df_meshes_style.color.loc[(id_sample, id_scan)],#
                #linewidth=0,
                #alpha=0.5)
            ),
            zorder=100,
        )

    if 'time_bar_top' in add_text_labels or 'time_bar_bottom' in add_text_labels:
        mesh_style = analysis_parameters.df_meshes_style.loc[(id_sample, id_scan)]
        height = tools.get_ax_text_height(plt.gcf(), ax, fontsize=7,)*1.5
        if 'time_bar_top' in add_text_labels:
            #mesh_color = analysis_parameters.df_meshes_style.color.loc[(id_sample, id_scan)]
            x0, y0, width, height = (
                0,
                1, ##1.02,
                1,
                height
            )#0.06
            rect_bot = patches.Rectangle(
                (x0, y0), width, height,
                transform=ax.transAxes,#transform=ax.transData, #if changed change below
                # color='gray',
                fc=mesh_style.color,  # (0.4,0.4,0.4,0.2),
                #ec='black',#'(0.8, 0.8, 0.8,),
                #linewidth=0,
                #alpha=0.3,
                # zorder=0
                #linestyle='--',
                clip_on=False,
                zorder=0, #100,
            )

            ax.add_patch(rect_bot)

            ax.text(
                x0+width/2, # for center
                # x0+width*0.01, for left
                y0+height/2,
                mesh_style.id_map_roman, #+ ': 100 mL min$^{-1}$, 0 A cm$^{-2}$, 60°C',
                transform=ax.transAxes,
                fontsize=7,
                ha='center',  # 'left',
                va='center',
                zorder=100,
            )

            if 'connection_lines' in add_text_labels:
                if connection_lines_to_rect is not None and connection_lines_to_rects_ax is not None:
                    # for rect_top in connection_lines_to_rects:
                    draw_Boxes_ConnectionPatch(
                        rect_top=connection_lines_to_rect,
                        rect_bot=rect_bot,
                        ax_top=connection_lines_to_rects_ax,
                        ax_bot=ax,
                        coord_transform_top=connection_lines_to_rects_transform,
                        coord_transform_bot='axes, axes',
                        color=mesh_style.color,
                        zorder=100,
                    )

        if 'time_bar_bottom' in add_text_labels:
            #print('time_bar_bottom')
            x0, y0, width, height = (
                0,
                -height, #1,  ##1.02,
                1,
               height
            )  # 0.06
            color_bot = patches.Rectangle(
                (x0, y0), width, height,
                transform=ax.transAxes,  # transform=ax.transData, #if changed change below
                # color='gray',
                fc=mesh_style.color,  # (0.4,0.4,0.4,0.2),
                # ec='black',#'(0.8, 0.8, 0.8,),
                # linewidth=0,
                # alpha=0.3,
                # zorder=0
                # linestyle='--',
                clip_on=False,
                zorder=0,  # 100,
            )
            ax.add_patch(color_bot)


    if 'land' in add_text_labels:
        plot_label_land(
            ax=ax,
            add_text='land_text' in add_text_labels,
        )

    if 'interfaces' in add_text_labels:
        if id_sample is None or id_sample not in analysis_parameters.df_interfaces_CCL.index:
            if id_sample is None:
                warnings.warn('id_sample not given, fall back to 4_X3')
            else:
                warnings.warn('interfaces for this sample not defined, fall back to 4_X3')
            id_sample = '4_X3'

        if interface_which == 'manual':
            df_interface_data = analysis_parameters.df_interfaces_CCL.loc[id_sample]
        elif interface_which == 'individual':
            df_interface_data = get_interface_data(
                self,
                id_sample,
                id_scan,
            )
        else:
            raise NotImplementedError(f'Cant handle interface_which={interface_which}')

        for interface_col in ['cell_z_interface_CCL_PEM__mm', 'cell_z_interface_CCL_GDL__mm']:
            x, y = df_interface_data['cell_y__mm'], df_interface_data[interface_col]
            spl = scipy.interpolate.make_smoothing_spline(x, y, lam=0.001)

            ax.plot(
                x,
                spl(x),
                color=color_map_interfaces,
                linestyle='--',
                zorder=100,
            )

        y_CCL = (df_interface_data['cell_z_interface_CCL_PEM__mm'].iloc[0:5].mean() +
                 df_interface_data['cell_z_interface_CCL_GDL__mm'].iloc[0:5].mean()) / 2
        y_distance_interfaces = abs(df_interface_data['cell_z_interface_CCL_PEM__mm'].iloc[0] -
                                 df_interface_data['cell_z_interface_CCL_GDL__mm'].iloc[0])
        #print(y_CCL, y_distance_interfaces)

    if 'components' in add_text_labels:
        ax.text(
            x0_offset_nobbox,  # x0_offset,  #
            -0.08,#y_CCL + y_distance_interfaces,
            'PEM',
            va='center',
            ha='left',
            color=color_map_interfaces,fontsize=7,
            #bbox=dict(facecolor='grey', linewidth=0, alpha=0.5)
            zorder=100,
        )
        ax.text(
            x0_offset_nobbox,  # x0_offset,  # x0_offset_nobbox,
            y_CCL,
            'CCL',
            va='center',
            ha='left',
            color=color_map_interfaces,fontsize=7,
            #bbox=dict(facecolor='grey', linewidth=0, alpha=0.5)
            zorder=100,
        )
        ax.text(
            x0_offset_nobbox,  # x0_offset,  # x0_offset_nobbox,
            -0.22,#y_CCL - y_distance_interfaces,
            'GDL',
            va='center',
            ha='left',
            color=color_map_interfaces,fontsize=7,
            #bbox=dict(facecolor='grey', linewidth=0, alpha=0.5)
            zorder=100,
        )
    # reset ax lims
    ax.set(xlim=xlim, ylim=ylim)


def plot_label_land(
        ax,
        add_text=True,
        grey_shade=0.8
):
    ylim = ax.get_ylim()
    y0_offset = 0  # 0.005
    height = 0.17 * (max(ylim) - min(ylim))  # 0.03

    lands_channel_props = [
        {
            'name': 'land',
            'x0s': [-1, 0.5],
            'width': 0.5,
            'color': (grey_shade, grey_shade, grey_shade),
            'text_write': [True, True, ],
        },
        # {
        #    'name': 'channel',
        #    'x0s': [-2, -0.5, 1],
        #    'width': 1,
        #    'color': 'white',
        #    'text_write': [False, True, False],
        # },
    ]
    for land_channel_prop in lands_channel_props:
        for x0, text_write in zip(land_channel_prop['x0s'], land_channel_prop['text_write']):
            x0, y0, w, h = x0, ylim[0] + y0_offset, land_channel_prop['width'], height
            xc = x0 + w / 2
            yc = y0 + h / 2

            rect = patches.Rectangle(
                (x0, y0), w, h,
                transform=ax.transData,
                # color='gray',
                fc=(0, 0, 0, 0),  # (0.4,0.4,0.4,0.2),
                ec=land_channel_prop['color'],
                # linewidth=3,
                # alpha=0.3,
                # zorder=0
                linestyle='--',
                zorder=100,
            )
            ax.add_patch(rect)
            if text_write and add_text:
                ax.text(
                    xc, yc, land_channel_prop['name'], va='center', ha='center', color=land_channel_prop['color'],
                    fontsize=7,
                    zorder=100,
                )


def gs_plot_label_land_outer(
        fig,
        gs,
        ax_parent,
        ax_parent_above=True,
        add_text_land=True,
        add_text_channel=True,
        draw_ticks=False,
        xlabels=True,
):
    ax_landchannel = fig.add_subplot(gs, sharex=ax_parent)
    ax_landchannel.set_yticks([])
    if xlabels:
        ax_landchannel.set_xlabel(label_y_cell__mm)
    else:
        #ax_landchannel.set_xticklabels([])
        ax_landchannel.tick_params(labelbottom=False, labeltop=False)
    if not ax_parent_above:
        ax_landchannel.tick_params(labelbottom=False, labeltop=True)
        ax_landchannel.xaxis.set_label_position('top')

    if not draw_ticks:
        #ax_landchannel.tick_params(which='both', bottom=False, top=False)
        ax_landchannel.tick_params(which='both', bottom=ax_parent_above, top=not ax_parent_above)
        ax_parent.tick_params(which='both', bottom=not ax_parent_above, top=ax_parent_above)

    land_channel_xlims = ax_landchannel.get_xlim()
    broad_map = land_channel_xlims[0] < -1.5 and land_channel_xlims[1] > 1.5

    lands_channel_props = [
        {
            'name': ['land']*2,  # if not broad_map else ['l.']*4,
            'x0s': [-1, 0.5,],  #  if not broad_map else [-2.5, -1, 0.5, 2],
            'width': 0.5,
            'color': color_land,
            'text_write': [add_text_land, add_text_land, ],  #  if not broad_map else [add_text_land, ] *4,
            'text_color': 'white',
        },
        {
            'name': ['ch.', 'channel', 'ch.'],  #  if not broad_map else ['ch.', ]*5,
            'x0s': [-2, -0.5, 1],  #  if not broad_map else [-3.5, -2, -0.5, 1, 2.5 ],
            'text_xc': [-1.3, 0, 1.3],  #  if not broad_map else [None, ]*5,
            'width': 1,
            'color': color_channel, #'white',
            'text_write': [add_text_channel] * 3,  #  if not broad_map else [False, add_text_channel, add_text_channel, add_text_channel, False],  # [False, add_text_channel, False],
            'text_color': 'black',
        },
    ]
    for land_channel_prop in lands_channel_props:
        for n, (x0, text_write) in enumerate(zip(land_channel_prop['x0s'], land_channel_prop['text_write'])):
            x0, y0, w, h = x0, 0, land_channel_prop['width'], 1
            xc = x0 + w / 2
            yc = y0 + h / 2

            rect = patches.Rectangle(
                (x0, y0), w, h,
                transform=ax_landchannel.transData,
                # color='gray',
                fc=land_channel_prop['color'],#(0, 0, 0, 0),  # (0.4,0.4,0.4,0.2),
                ec='black',
                # linewidth=3,
                # alpha=0.3,
                # zorder=0
                #linestyle='--',
                zorder=0,
            )
            ax_landchannel.add_patch(rect)

            if 'text_xc' in land_channel_prop.keys():
                if land_channel_prop['text_xc'][n] is not None:
                    xc = land_channel_prop['text_xc'][n]

            if text_write: # and add_text:
                ax_landchannel.text(
                    xc,
                    yc,
                    land_channel_prop['name'][n],
                    va='center',
                    ha='center',
                    color=land_channel_prop['text_color'],  # 'black', #'white', #land_channel_prop['color'],
                    fontsize=7,
                    zorder=1,
                )
    return ax_landchannel


def gs_plot_label_component_outer(
        self,
        id_sample,
        fig,
        gs,
        ax_parent,
        n_plot_label=None,  # only for axis='y' required
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        draw_ticks=False,
        ax_parent_right=True,
        id_scan=None,  # only for axis='y' required
        axis='y',
):
    if axis=='y':
        ax_components = fig.add_subplot(gs, sharey=ax_parent)
        ax_components.set_xticks([])
        ax_components.set_ylabel(label_z_cell__mm)
        n_plot_label = add_plot_label(ax_components, n_plot_label, x_offset=plot_label_x_offset, y_offset=plot_label_y_offset)
        ylim =ax_parent.get_ylim()

        if not draw_ticks:
            #ax_components.tick_params(which='both',left=False, right=False)
            ax_components.tick_params(which='both', left=ax_parent_right, right=not ax_parent_right)
            ax_parent.tick_params(which='both', left=not ax_parent_right, right=ax_parent_right)
        df_interface_data = get_interface_data(
            self,
            id_sample,
            id_scan,
        ).loc[lambda df: (
            # sort out data points neglected due to zóom in
            (df.cell_y__mm > min(ax_parent.get_xlim()))
            & (df.cell_y__mm < max(ax_parent.get_xlim()))
        )]

        lim_ACL = [-0.03, ylim[1]]
        component_styles = [
            {
                'name': 'ACL',
                'color': color_ACL,
                'ylim': lim_ACL,
            },
            {
                'name': 'PEM',
                'color': color_PEM,
                'ylim': [df_interface_data['cell_z_interface_CCL_PEM__mm'].iloc[0:5].mean(),
                         lim_ACL[0]],
            },
            {
                'name': 'CCL',
                'color': color_CCL,
                'ylim': [df_interface_data['cell_z_interface_CCL_GDL__mm'].iloc[0:5].mean(),
                         df_interface_data['cell_z_interface_CCL_PEM__mm'].iloc[0:5].mean(), ],
            },
            {
                'name': 'GDL',
                'color': color_GDL,
                'ylim': [ylim[0],
                         df_interface_data['cell_z_interface_CCL_GDL__mm'].iloc[0:5].mean()],
            },
        ]
        for component_style in component_styles:
            x0, y0, w, h = 0, component_style['ylim'][0], 1, component_style['ylim'][1] - component_style['ylim'][0]
            xc = x0 + w / 2
            yc = y0 + h / 2

            rect = patches.Rectangle(
                (x0, y0), w, h,
                transform=ax_components.transData,
                # color='gray',
                fc=component_style['color'],  # (0, 0, 0, 0),  # (0.4,0.4,0.4,0.2),
                ec='black', # color_map_interfaces if component_style['name'] == 'CCL' else None,  #
                # linewidth=3,
                # alpha=0.3,
                # zorder=0
                #linestyle='--',
                zorder=0,
            )
            ax_components.add_patch(rect)

            ax_components.text(
                xc+0.05, yc, component_style['name'], va='center', ha='center',
                color='white',  # 'black',  # land_channel_prop['color'],
                fontsize=7,
                zorder=1,
            )
        return ax_components, n_plot_label

    elif axis == 'x':
        ax_components = fig.add_subplot(gs, sharex=ax_parent)
        ax_components.set_yticks([])
        ax_components.set_xlabel(label_z_cell__mm)
        ax_parent.set_xlabel('')

        xlim = ax_parent.get_xlim()

        if not draw_ticks:
            # ax_components.tick_params(which='both',left=False, right=False)
            ax_components.tick_params(which='both', bottom=ax_parent_right, top=not ax_parent_right)
            ax_parent.tick_params(which='both', bottom=not ax_parent_right, top=ax_parent_right,
                                  labelbottom=False, labeltop=False)


        component_styles = [
            {
                'name': 'PTL',
                'color': color_PTL,
                'xlim': [0.01, 0.27],
                'y0': 0,
            },
            {
                'name': 'ACL',
                'color': color_ACL,
                'xlim': [-0.03, 0.03],
                'y0': 0.5,
            },
            {
                'name': 'PEM',
                'color': color_PEM,
                'xlim': [-0.01, -0.17],
                'y0': 0,
            },
            {
                'name': 'CCL',
                'color': color_CCL,
                'xlim': analysis_parameters.cell_z_integrate_lims,
                'y0': 0.5,
            },
            {
                'name': 'GDL',
                'color': color_GDL,
                'xlim': [-0.17, -0.48],
                'y0': 0,
            },
        ]
        for component_style in component_styles:
            y0 = component_style['y0']
            h = 0.5
            x0 = max([min(component_style['xlim']), min(xlim)])
            x1 = min([max(component_style['xlim']), max(xlim)])
            w = x1-x0

            #print(w)
            xc = x0 + w / 2
            yc = y0 + h / 2

            rect = patches.Rectangle(
                (x0, y0), w, h,
                transform=ax_components.transData,
                # color='gray',
                fc=component_style['color'],  # (0, 0, 0, 0),  # (0.4,0.4,0.4,0.2),
                ec='black',  # color_map_interfaces if component_style['name'] == 'CCL' else None,  #
                # linewidth=3,
                # alpha=0.3,
                # zorder=0
                # linestyle='--',
                zorder=0,
            )
            ax_components.add_patch(rect)

            ax_components.text(
                xc, yc, component_style['name'], va='center', ha='center',
                color='white',  # 'black',  # land_channel_prop['color'],
                fontsize=7,
                zorder=1,
            )
        return ax_components, n_plot_label
def draw_Boxes_ConnectionPatch(
        rect_top,
        rect_bot,
        ax_top,
        ax_bot,
        coord_transform_top,
        coord_transform_bot,
        **kwargs,
):

    # Draw connections using figure coordinates
    def axes_to_fig_coords(ax, x, y, coord_transform):
        if coord_transform == 'data, axes':
            return ax.transAxes.inverted().transform(ax.transData.transform((x, y)))[0], y
        elif coord_transform == 'axes, axes':
            return x, y
        else:
            raise NotImplementedError(f'coord_transform {coord_transform} not implemented')

    x_margin_percent_size = 0.01
    y_margin_percent_size = 0.1

    x_top, y_top = rect_top.get_xy()
    width = rect_top.get_width()
    height = rect_top.get_height()
    x_margin = x_margin_percent_size * width
    y_margin = y_margin_percent_size * height
    top_left = axes_to_fig_coords(ax_top, x_top+x_margin, y_top+y_margin, coord_transform_top)
    top_right = axes_to_fig_coords(ax_top, x_top + width-x_margin, y_top+y_margin, coord_transform_top)

    x_bot, y_bot = rect_bot.get_xy()
    width = rect_bot.get_width()
    height = rect_bot.get_height()
    x_margin = x_margin_percent_size * width
    y_margin = y_margin_percent_size * height
    bot_left = axes_to_fig_coords(ax_bot, x_bot+x_margin, y_bot + height-y_margin, coord_transform_bot)
    bot_right = axes_to_fig_coords(ax_bot, x_bot + width-x_margin, y_bot + height-y_margin, coord_transform_bot)

    # Create connection lines (figure fraction coords)

    for ptA, ptB in [(top_left, bot_left), (top_right, bot_right)]:
        con = patches.ConnectionPatch(
            xyA=ptA, coordsA='axes fraction',
            xyB=ptB, coordsB='axes fraction',
            axesA=ax_top, axesB=ax_bot,
            **kwargs,
        )
        ax_bot.add_artist(con)


def get_interface_data(
        self,
        id_sample,
        id_scan,
    ):
    required_cols = ['interface_CCL_PEM', 'interface_CCL_GDL']
    if not all([col in self.df_positions.columns for col in required_cols]):
        self.define_components(include=required_cols)

    df_positions_selected = self.df_positions.loc[lambda df: (
        (df.index.get_level_values('id_sample') == id_sample)
        & (df.index.get_level_values('id_scan') == id_scan)
    )].copy()

    #if not df_positions_selected.interface_CCL_PEM.any(): then this will fail
    df_interface_data = df_positions_selected\
        .loc[
            lambda df: df.interface_CCL_PEM,
            ['cell_y_round__mm', 'cell_y__mm']
        ]\
        .join(
            df_positions_selected.set_index('cell_y_round__mm')\
                .loc[lambda df: df.interface_CCL_PEM, 'cell_z__mm']\
                .rename('cell_z_interface_CCL_PEM__mm'),
            on='cell_y_round__mm'
        ).join(
            df_positions_selected.set_index('cell_y_round__mm')\
                .loc[lambda df: df.interface_CCL_GDL, 'cell_z__mm']\
                .rename('cell_z_interface_CCL_GDL__mm'),
            on='cell_y_round__mm'
        ).sort_values('cell_y__mm')

    return df_interface_data


def zscan_waxs_interactive(
        df_scans_selected,
        df_positions,
        scene,
        material_color_map,
        plot_style_add_margins_between_subplots=None,
        gs_kwargs=None,
        ax_linescan_waxs_data_col='p3_Ir_3_norm',
        ax_linescan_xrf_data_col='fx_det0_Ir64_norm',
        ax_linescan_data_axis='y',
        cell_y__mm='cell_y__mm',
        cell_z__mm='cell_z__mm',
):
    zscan_interactive(**locals(), which_waxs_xrf='waxs')


def yscan_waxs_interactive(
        df_scans_selected,
        df_positions,
        scene,
        material_color_map,
        plot_style_add_margins_between_subplots=None,
        gs_kwargs=None,
        ax_linescan_waxs_data_col='p3_bkg_norm',
        ax_linescan_xrf_data_col='fx_det0_Ir64_norm',
        ax_linescan_data_axis='x',
        cell_y__mm='cell_y__mm',
        cell_z__mm='cell_z__mm',
):
    yscan_interactive(**locals(), which_waxs_xrf='waxs')


def zscan_interactive(
        df_scans_selected,
        df_positions,
        scene,
        material_color_map,
        plot_style_add_margins_between_subplots=None,
        gs_kwargs=None,
        ax_linescan_waxs_data_col='p3_Ir_3_norm',
        ax_linescan_xrf_data_col='fx_det0_Ir64_norm',
        ax_linescan_data_axis='y',
        cell_y__mm='cell_y__mm',
        cell_z__mm='cell_z__mm',
        which_waxs_xrf='waxs'
):
    if plot_style_add_margins_between_subplots is None:
        plot_style_add_margins_between_subplots = {'hspace': 2}
    if gs_kwargs is None:
        gs_kwargs = dict(nrows=3, ncols=3, height_ratios=[1, 1, 1])
    _scan_interactive(**locals())


def yscan_interactive(
    df_scans_selected,
    df_positions,
    scene,
    material_color_map,
    plot_style_add_margins_between_subplots=None,
    gs_kwargs=None,
    ax_linescan_waxs_data_col='p3_bkg_norm',
    ax_linescan_xrf_data_col='fx_det0_Ir64_norm',
    ax_linescan_data_axis='x',
    cell_y__mm='cell_y__mm',
    cell_z__mm='cell_z__mm',
    which_waxs_xrf='waxs'
):
    if plot_style_add_margins_between_subplots is None:
        plot_style_add_margins_between_subplots = {'hspace': 0, 'wspace': 2}
    if gs_kwargs is None:
        gs_kwargs = dict(nrows=3, ncols=2, )
    _scan_interactive(**locals())


def _scan_interactive(
        df_scans_selected,
        df_positions,
        scene,
        material_color_map,
        plot_style_add_margins_between_subplots,
        gs_kwargs,
        ax_linescan_waxs_data_col,
        ax_linescan_xrf_data_col,
        ax_linescan_data_axis,
        cell_y__mm,
        cell_z__mm,
        which_waxs_xrf: str,  # 'waxs', 'xrf', 'both' (not developed),
):
    if which_waxs_xrf not in ['waxs', 'xrf']:  # 'both']:
        raise ValueError(f"which_waxs_xrf must be one of ['waxs', 'xrf']")
    #df_scans_selected = h5Data_object.df_scans.loc[lambda df: df.name_scan == name_scan].copy()

    df_positions_selected = df_positions.loc[
        lambda df: df.index.get_level_values('id_scan').isin(
            df_scans_selected.index.get_level_values('id_scan')
        )
    ].copy()

    df_positions_selected.loc[:, 'color'] \
        = df_positions_selected.apply(
        lambda row: cell_beam_crossing.get_main_material_color(
            cell_y__mm=row[cell_y__mm],
            cell_z__mm=row[cell_z__mm],
            scene=scene,
            material_color_map=material_color_map,
        ),
        axis=1)

    with plt.rc_context(plot.get_style(
            style='doubleColumnJoule',
            add_margins={'left': 0.3, 'top': 0.3},
            add_margins_between_subplots=plot_style_add_margins_between_subplots,
            increase_fig_height=2,
            interactive=True,
            add_params={'figure.dpi':200},
    )):
        fig = plt.figure()

        gs = gridspec.GridSpec(**gs_kwargs)
        """
        ax_cell = fig.add_subplot(gs[0,0], sharey=ax_cell)
        """
        ax_cell = cell_beam_crossing.plot_part_material_maps(
            fig=fig,
            gs_select=gs[
                0 if ax_linescan_data_axis == 'y' else -1,
                0,
            ],
            add_cbars=False
        )

        ax_cell.axis('equal')

        ax_linescan_waxs = fig.add_subplot(
            gs[
                0 if ax_linescan_data_axis == 'y' else 1,
                1 if ax_linescan_data_axis == 'y' else 0,
            ],
            sharex=ax_cell if ax_linescan_data_axis == 'x' else None,
            sharey=ax_cell if ax_linescan_data_axis == 'y' else None,
            zorder=-1,  # hide tick and axis labels
        )
        ax_linescan_xrf = fig.add_subplot(
            gs[
                0,
                2 if ax_linescan_data_axis == 'y' else 0,
            ],
            sharex=ax_cell if ax_linescan_data_axis == 'x' else None,
            sharey=ax_cell if ax_linescan_data_axis == 'y' else None,
            zorder=-2,  # hide tick and axis labels
        )

        ax_cell.set_title('cell', loc='right', y=0.8)
        ax_linescan_waxs.set_title('WAXS', loc='right', y=0.8)
        ax_linescan_xrf.set_title('XRF', loc='right', y=0.8)

        scatter_props = dict(
            data=df_positions_selected,  # d.df_positions,
            linestyle='-',
            marker='.',
            c='color',
        )




        df_scans_selected = df_scans_selected.dataset \
            .add_column('label', values=df_scans_selected.name_scan) \
            .scatter(
                x_col=cell_y__mm,
                y_col=cell_z__mm,
                ax=ax_cell,
                **scatter_props,
            ) \
            .scatter(
                x_col=ax_linescan_waxs_data_col if ax_linescan_data_axis == 'y' else cell_y__mm,
                y_col=ax_linescan_waxs_data_col if ax_linescan_data_axis == 'x' else cell_z__mm,
                ax=ax_linescan_waxs,
                **scatter_props,
            ) \
            .scatter(
                x_col=ax_linescan_xrf_data_col if ax_linescan_data_axis == 'y' else cell_y__mm,
                y_col=ax_linescan_xrf_data_col if ax_linescan_data_axis == 'x' else cell_z__mm,
                ax=ax_linescan_xrf,
                **scatter_props,
            ) \
            .return_dataset()

        axs_interactive = []
        if which_waxs_xrf in ['xrf', ]:  # 'both']:
            ax_interactive_xrf = fig.add_subplot(
                gs[1, :] if ax_linescan_data_axis == 'y' else gs[:2, 1],
            )
            axs_interactive += [ax_interactive_xrf]
            df_positions_selected.dataset \
                .add_column('label', values=df_positions_selected.index.get_level_values('id_position')) \
                .plot(
                    # rowindexer=d.df_scans.nth_optimization==True,
                    x_col='E_xrf__keV',
                    y_col='fx_det0_norm',
                    ax=ax_interactive_xrf,
                    # data=d.df_positions,
                    # axlabel_auto=False,
                )

        elif which_waxs_xrf in ['waxs', ]:  # 'both']:
            ax_interactive_diffract = fig.add_subplot(
                gs[1, :] if ax_linescan_data_axis == 'y' else gs[:2, 1],
            )
            axs_interactive += [ax_interactive_diffract]
            # plt.setp(ax_interactive_diffract.get_yticklabels(), visible=False)

            # df_positions_selected.loc[:, 'id_waxs_raw'] \
            #   = df_positions_selected.id_waxs / 2999 * 1500  # why that?
            df_positions_selected.dataset \
                .add_column('label', values=df_positions_selected.index.get_level_values('id_position')) \
                .plot(
                # rowindexer=d.df_scans.nth_optimization==True,
                x_col='q__A^-1',  # 'id_waxs_raw',#
                y_col='intensity',
                ax=ax_interactive_diffract,
                # data=d.df_positions,
                # axlabel_auto=False,
            )
            axs_waxs_lit = plot_waxs_lit(gs_select=gs[2, :] if ax_linescan_data_axis == 'y' else gs[2, 1],
                                         fig=fig,
                                         ax_diffract=ax_interactive_diffract,
                                         material_color_map=material_color_map,
                                         )
        if ax_linescan_data_axis == 'x':
            for ax_n, ax in enumerate([ax_cell, ax_linescan_waxs, ax_linescan_xrf]):
                ax_lims = ax.get_xlim()
                ax.hlines(0,
                          ax_lims[0],
                          ax_lims[1],
                          color='black',
                          linestyle='--',
                          zorder=0)
                ax.set_xlim(ax_lims)

                if ax_n > 0:
                    plt.setp(ax.get_yticklabels(), visible=False)
                    # ax.set_ylabel('')
        elif ax_linescan_data_axis == 'y':
            for ax_n, ax in enumerate([ax_cell, ax_linescan_waxs, ax_linescan_xrf]):
                ax_lims = ax.get_xlim()
                ax.hlines(0,
                          ax_lims[0],
                          ax_lims[1],
                          color='black',
                          linestyle='--',
                          zorder=0)
                ax.set_xlim(ax_lims)

                if ax_n > 0:
                    plt.setp(ax.get_yticklabels(), visible=False)
                    # ax.set_ylabel('')

        def get_lims_margin(
                limit_min,
                limit_max,
                margin=0.05,
                margin_abs_min=0,
        ):
            margin_abs = (limit_max - limit_min) * margin
            margin_abs = margin_abs if margin_abs > margin_abs_min else margin_abs_min
            out = [limit_min - margin_abs, limit_max + margin_abs]
            return out

        ax_cell.set_xlim(get_lims_margin(*df_positions_selected[cell_y__mm].agg(['min', 'max', ]).values, ))
        ax_cell.set_ylim(get_lims_margin(
            *df_positions_selected[cell_z__mm].agg(['min', 'max', ]).values,
            margin_abs_min=0.1)
        )

        start_position = 0

        interactive_output = widgets.Output()
        slider_select_position = widgets.IntSlider(
            value=start_position,
            min=0,
            max=len(df_positions_selected.index) - 1,
            step=1,
            description='id_position:',
            disabled=False,
            continuous_update=True,
            orientation='horizontal',
            readout=True,
        )

        def on_slider_select_position(changed_value):
            # self.time = changed_value.new
            with interactive_output:
                clear_output()
                # print(len(self.data['t']))
                print(changed_value.old, ' --> ', changed_value.new)

            update_plot(id_position=changed_value.new)

        def update_plot(id_position):
            df_row = df_positions_selected.iloc[
                id_position]  # .loc[lambda df: df.index.get_level_values('id_position')==id_position

            lines = points + highlighted_lines
            for line in lines:
                with interactive_output:
                    print(line.axes.get_xlabel(), line.axes.get_ylabel())
                    if 'cell_y__mm' in line.axes.get_xlabel():
                        print(f'{line.axes.get_xlabel()} = {df_row[line.axes.get_xlabel()]}')
                    if 'cell_z__mm' in line.axes.get_ylabel():
                        print(f'{line.axes.get_ylabel()} = {df_row[line.axes.get_ylabel()]}')
                line.set_data([df_row[line.axes.get_xlabel()]],
                              [df_row[line.axes.get_ylabel()]])

            fig.canvas.draw()

        # points in top graphs
        points = []
        for ax_n, ax in enumerate([ax_cell, ax_linescan_waxs, ax_linescan_xrf]):
            point, = ax.plot([0], [0], color='orange', marker='o', linestyle='')
            points += [point]
        # highlighted waxs diffractogram
        highlighted_lines = []
        for ax_interactive in axs_interactive:
            line, = ax_interactive.plot([0], [0], color='orange', marker='', linestyle='-')
            highlighted_lines += [line]
        update_plot(id_position=start_position)

        slider_select_position.observe(on_slider_select_position, 'value')

        if ax_linescan_data_axis == 'x':
            fig.align_xlabels([ax_linescan_xrf, ax_linescan_waxs, ax_cell])
        elif ax_linescan_data_axis == 'y':
            fig.align_ylabels([ax_linescan_xrf, ax_linescan_waxs, ax_cell])

        plt.show()
        display(widgets.VBox([slider_select_position, interactive_output]))


def get_lims_margin(
        limit_min,
        limit_max,
        margin=0.05,
        margin_abs_min=0,
):
    margin_abs = (limit_max - limit_min) * margin
    margin_abs = margin_abs if margin_abs > margin_abs_min else margin_abs_min
    out = [limit_min - margin_abs, limit_max + margin_abs]
    return out


def get_waxs_lit(
        material_color_map=None,
        path=paths.path_to_waxs_literature,
        normalize=True,
        xlim=None,
):
    material_color_map = cell_beam_crossing.get_default_material_color_map(material_color_map)
    id_diffract = 0
    df_waxs_lit_data = pd.DataFrame()
    df_waxs_lit_exp = pd.DataFrame()

    for folder in path.iterdir():
        if folder.name[0] != '.':  # exclude .ipynb-checkpoints folder
            id_diffract_material = 0
            material = folder.name
            # print(folder.name)
            for csv_file in Path(path / material).glob('*.csv'):
                if not csv_file.name.endswith('_off.csv'):
                    # print(csv_file)
                    df_data = pd.read_csv(csv_file, header=0, names=['q__A^-1', 'intensity'])
                    if len(df_data.index) == 0:
                        print('Literature waxs file is empty.')
                        # insert dummy data
                        df_data.loc[0] = [0,0]
                        #raise FileError()
                    df_data.index.name = 'id_diffract_data'
                    df_data.loc[:, 'id_diffract'] = id_diffract
                    df_data = df_data.reset_index().set_index(['id_diffract', 'id_diffract_data'])
                    if normalize:
                        if xlim is not None:
                            df_data.loc[:, 'intensity'] = df_data.intensity / df_data.loc[lambda df: (
                                    (df['q__A^-1'] > min(xlim))
                                    & (df['q__A^-1'] < max(xlim))
                            )].intensity.max()
                        else:
                            df_data.loc[:, 'intensity'] = df_data.intensity / df_data.intensity.max()
                    # display(df_data)

                    df_exp = pd.DataFrame.from_dict({'id_diffract': [id_diffract],
                                                     'id_diffract_material': [id_diffract_material],
                                                     'material': [material],
                                                     'path': [csv_file],
                                                     'icsd_id': [csv_file.name.split('#')[1].split('.')[0] if '#' in csv_file.name else ''], # 'ICSD ' + 
                                                     'color': [material_color_map.get(material, 'red')],
                                                     }).set_index('id_diffract')
                    # display(df_exp)

                    df_waxs_lit_data = pd.concat([df_waxs_lit_data, df_data])
                    df_waxs_lit_exp = pd.concat([df_waxs_lit_exp, df_exp])

                    id_diffract += 1
                    id_diffract_material += 1

            # read source from paper_source.txt
            # [file for file in Path(path / material).glob('*.txt')]
            file_paper_source = (Path(path / material) / 'paper_source.txt')
            if file_paper_source.is_file():
                with open(file_paper_source, 'r', encoding='utf-8') as openfile:
                    source = openfile.readlines()[0].strip('\n')
                df_waxs_lit_exp.loc[lambda df: df.material == material, 'source'] = source

    return df_waxs_lit_exp, df_waxs_lit_data


def plot_waxs_lit(
        gs_select,
        fig,
        ax_diffract,
        material_color_map=None,
        xlim=None,
):
    # ax_diffract_peak_ident = fig.add_subplot(gs[2,1], sharex=ax_diffract, )
    df_waxs_lit_exp, df_waxs_lit_data = get_waxs_lit(material_color_map=material_color_map)
    df_waxs_lit_exp_selected = df_waxs_lit_exp.copy()
    # df_waxs_lit_exp_selected = df_waxs_lit_exp_selected.loc[lambda df: df.id_diffract_material==0] # only one diffractogram per material
    n_lit_axs = len(df_waxs_lit_exp_selected.index)
    gs_waxs_lit = gs_select.subgridspec(nrows=n_lit_axs, ncols=1)
    axs_waxs_lit = []
    for n, (index, row) in enumerate(df_waxs_lit_exp_selected.iterrows()):
        ax = fig.add_subplot(gs_waxs_lit[n], sharex=ax_diffract)
        axs_waxs_lit += [ax]

        ax.plot('q__A^-1',
                'intensity',
                data=df_waxs_lit_data.loc[(index,), :],
                label=f'{row.material}: {row.icsd_id}',
                color=row.color,
                )
        if n < n_lit_axs-1:
            #ax.set_xticks([])
            plt.setp(ax.get_xticklabels(), visible=False)
        ax.set_yticks([])
        ax.legend(fontsize=6)
    return axs_waxs_lit


def mesh_waxs_interactive(
        h5Data_object,
        d_df_scans_selector,
        scene,
        material_color_map,
        ax_linescan_waxs_data_col='p3_Ir_3_norm',
        ax_linescan_xrf_data_col='fx_det0_Ir64_norm',
        cell_y__mm='cell_y__mm',
        cell_z__mm='cell_z__mm',
):
    id_position_y_start = 0
    id_position_z_start = 0

    df_scans_selected = h5Data_object.df_scans.loc[d_df_scans_selector].copy()

    if len(df_scans_selected.index) > 1:
        raise ValueError('Maximum one scan')

    id_sample = df_scans_selected.index.get_level_values('id_sample')[0]
    id_scan = df_scans_selected.index.get_level_values('id_scan')[0]

    df_positions_selector = (
            (h5Data_object.df_positions.index.get_level_values('id_sample').isin(df_scans_selected.index.get_level_values('id_sample')))
             & (h5Data_object.df_positions.index.get_level_values('id_scan').isin(df_scans_selected.index.get_level_values('id_scan')))
        )
    h5Data_object.get_df_positions_color(
            scene=scene,
            material_color_map=material_color_map,
            df_positions_selector=df_positions_selector,
            cell_y__mm=cell_y__mm,
            cell_z__mm=cell_z__mm,
    )
    df_positions_selected = h5Data_object.df_positions.loc[df_positions_selector].copy()

    df_scans_y, df_scans_z, df_positions_y, df_positions_z\
        = h5Data_object.df_scans_positions_for_mesh(id_sample, id_scan)

    df_positions_y.loc[:, 'color_material'] = df_positions_y.color
    df_positions_z.loc[:, 'color_material'] = df_positions_z.color

    with plt.rc_context(plot.get_style(
            style='doubleColumnJoule',
            add_margins={'left': 0.3, 'top': 0.3},
            add_margins_between_subplots={'hspace': 0, 'wspace': 2},
            increase_fig_height=2,
            interactive=True,
    )):
        fig = plt.figure()

        gs = gridspec.GridSpec(3,3)
        """
        ax_cell = fig.add_subplot(gs[0,0], sharey=ax_cell)
        """
        ax_cell = cell_beam_crossing.plot_part_material_maps(
            fig=fig,
            gs_select=gs[2,0],
            add_cbars=False
        )

        #ax_cell.axis('equal')

        ax_zlinescan_waxs = fig.add_subplot(
            gs[2, 1],
            sharey=ax_cell,
            zorder=-1,  # hide tick and axis labels
        )
        ax_zlinescan_xrf = fig.add_subplot(
            gs[2, 2],
            sharey=ax_cell,
            zorder=-2,  # hide tick and axis labels
        )
        ax_ylinescan_waxs = fig.add_subplot(
            gs[1, 0],
            sharex=ax_cell,
            zorder=-1,  # hide tick and axis labels
        )
        ax_ylinescan_xrf = fig.add_subplot(
            gs[0, 0],
            sharex=ax_cell,
            zorder=-2,  # hide tick and axis labels
        )
        plt.setp(ax_ylinescan_waxs.get_yticklabels(), visible=False)
        plt.setp(ax_ylinescan_xrf.get_yticklabels(), visible=False)

        ax_cell.set_title('cell', loc='right', y=0.8)
        for ax in [ax_zlinescan_waxs, ax_ylinescan_waxs]:
            ax.set_title('WAXS', loc='right', y=0.8)
        for ax in [ax_zlinescan_xrf, ax_ylinescan_xrf]:
            ax.set_title('XRF', loc='right', y=0.8)

        scatter_props = dict(
            #data=df_positions_selected,  # d.df_positions,
            linestyle='-',
            marker='.',
            c='color',
        )

        df_scans_selected.dataset\
            .scatter(
                x_col=cell_y__mm,
                y_col=cell_z__mm,
                ax=ax_cell,
                data=df_positions_selected,
                c='color',
                marker='.',
            )

        df_scans_z = df_scans_z.dataset \
            .add_column('label', values=df_scans_z.name_scan) \
            .plot(
                x_col=ax_linescan_waxs_data_col,
                y_col=cell_z__mm,
                ax=ax_zlinescan_waxs,
                data=df_positions_z,
                color='grey',
                alpha=0.1,
            ) \
            .scatter(
                x_col=ax_linescan_waxs_data_col,
                y_col=cell_z__mm,
                ax=ax_zlinescan_waxs,
                data=df_positions_z,
                alpha=0.1,
                ax_plot_object_name='scatter_waxs',
                **scatter_props,
            ) \
            .plot(
                x_col=ax_linescan_xrf_data_col,
                y_col=cell_z__mm,
                ax=ax_zlinescan_xrf,
                data=df_positions_z,
                color='grey',
                alpha=0.1,
            ) \
            .scatter(
                x_col=ax_linescan_xrf_data_col,
                y_col=cell_z__mm,
                ax=ax_zlinescan_xrf,
                data=df_positions_z,
                alpha=0.1,
                ax_plot_object_name='scatter_wxrf',
                **scatter_props,
            ) \
            .return_dataset()


        df_scans_y = df_scans_y.dataset \
            .add_column('label', values=df_scans_y.name_scan) \
            .plot(
                x_col=cell_y__mm,
                y_col=ax_linescan_waxs_data_col,
                ax=ax_ylinescan_waxs,
                data=df_positions_y,
                color='grey',
                alpha=0.1,
            ) \
            .scatter(
                x_col=cell_y__mm,
                y_col=ax_linescan_waxs_data_col,
                ax=ax_ylinescan_waxs,
                data=df_positions_y,
                alpha=0.1,
                ax_plot_object_name='scatter_waxs',
                **scatter_props,
            ) \
            .plot(
                x_col=cell_y__mm,
                y_col=ax_linescan_xrf_data_col,
                ax=ax_ylinescan_xrf,
                data=df_positions_y,
                color='grey',
                alpha=0.1,
            ) \
            .scatter(
                x_col=cell_y__mm,
                y_col=ax_linescan_xrf_data_col,
                ax=ax_ylinescan_xrf,
                data=df_positions_y,
                alpha=0.1,
                ax_plot_object_name='scatter_xrf',
                **scatter_props,
            ) \
            .return_dataset()
        ax_cell.set_xlim(get_lims_margin(*df_positions_selected[cell_y__mm].agg(['min', 'max', ]).values, ))
        ax_cell.set_ylim(get_lims_margin(
            *df_positions_selected[cell_z__mm].agg(['min', 'max', ]).values,
            margin_abs_min=0.1)
        )


        gs_diffract = gs[:2, 1:].subgridspec(4, 1, height_ratios=[1, 1, 0.8, 0.4])
        ax_diffract_y = fig.add_subplot(gs_diffract[0, 0])
        ax_diffract_z = fig.add_subplot(gs_diffract[1, 0], sharex = ax_diffract_y)

        df_positions_y.dataset \
            .add_column('label', values=df_positions_y.index.get_level_values('id_position_z')) \
            .plot(
                x_col='q__A^-1',  # 'id_waxs_raw',#
                y_col='intensity',
                ax=ax_diffract_y,
                alpha=0.2,
                #ax_plot_object_name='interactive_alpha',
            )
        df_positions_z.dataset \
            .add_column('label', values=df_positions_z.index.get_level_values('id_position_y')) \
            .plot(
                x_col='q__A^-1',  # 'id_waxs_raw',#
                y_col='intensity',
                ax=ax_diffract_z,
                alpha=0.2,
                #ax_plot_object_name='interactive_alpha',
            )

        axs_waxs_lit = plot_waxs_lit(
            gs_select=gs_diffract[2, :],
            fig=fig,
            ax_diffract=ax_diffract_z,
            material_color_map=material_color_map,
        )
        axs_waxs_lit[-1].set_xlabel(ax_diffract_z.get_xlabel())
        for ax in axs_waxs_lit[:-1] + [ax_diffract_y, ax_diffract_z]:
            plt.setp(ax.get_yticklabels(), visible=False)
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')

        ### interactive

        interactive_output = widgets.Output()
        slider_select_position_y = widgets.IntSlider(
            value=id_position_y_start,
            min=0,
            max=len(df_scans_z.index) - 1,
            step=1,
            description='id_position_y:',
            disabled=False,
            continuous_update=True,
            orientation='horizontal',
            readout=True,
        )
        slider_select_position_z = widgets.IntSlider(
            value=id_position_z_start,
            min=0,
            max=len(df_scans_y.index) - 1,
            step=1,
            description='id_position_z:',
            disabled=False,
            continuous_update=True,
            orientation='horizontal',
            readout=True,
        )

        def update_plot_alpha(id_position_y, id_position_z):
            df_scans_y.loc[:, 'color_line'] = 'grey'
            df_scans_z.loc[:, 'color_line'] = 'grey'
            df_scans_y.loc[lambda df: df.index.get_level_values('id_position_z') == id_position_z, 'color_line'] = 'orange'
            df_scans_z.loc[lambda df: df.index.get_level_values('id_position_y') == id_position_z, 'color_line'] = 'orange'


            df_scans_y.loc[:, 'alpha'] = 0.1
            df_scans_z.loc[:, 'alpha'] = 0.1
            df_scans_y.loc[lambda df: df.index.get_level_values('id_position_z') == id_position_z, 'alpha'] = 1
            df_scans_z.loc[lambda df: df.index.get_level_values('id_position_y') == id_position_y, 'alpha'] = 1

            df_scans_y.loc[:, 'zorder'] = 0
            df_scans_z.loc[:, 'zorder'] = 0
            df_scans_y.loc[lambda df: df.index.get_level_values('id_position_z') == id_position_z, 'zorder'] = 10
            df_scans_z.loc[lambda df: df.index.get_level_values('id_position_y') == id_position_y, 'zorder'] = 10

            df_positions_y.loc[:, 'color_line'] = df_positions_y.color_material
            df_positions_z.loc[:, 'color_line'] = df_positions_z.color_material
            df_positions_y.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values(
                        'id_position_y') == id_position_y)), 'color_line'] = 'orange'
            df_positions_z.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values(
                        'id_position_y') == id_position_y)), 'color_line'] = 'orange'

            df_positions_y.loc[:, 'alpha'] = 0
            df_positions_z.loc[:, 'alpha'] = 0
            df_positions_y.loc[lambda df: df.index.get_level_values('id_position_z') == id_position_z, 'alpha'] = 0.2
            df_positions_z.loc[lambda df: df.index.get_level_values('id_position_y') == id_position_y, 'alpha'] = 0.2
            df_positions_y.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values('id_position_y') == id_position_y)),
                               'alpha'] = 1
            df_positions_z.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values('id_position_y') == id_position_y)),
                               'alpha'] = 1

            df_positions_y.loc[:, 'zorder'] = 0
            df_positions_z.loc[:, 'zorder'] = 0
            df_positions_y.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values(
                        'id_position_y') == id_position_y)), 'zorder'] = 10
            df_positions_z.loc[lambda df: ((df.index.get_level_values('id_position_z') == id_position_z)
                                           & (df.index.get_level_values(
                        'id_position_y') == id_position_y)), 'zorder'] = 10
        #update_plot_alpha(id_position_y_start, id_position_z_start)

        def update_plot(value=0):
            id_position_y = slider_select_position_y.value
            id_position_z = slider_select_position_z.value
            with interactive_output:
                clear_output()
                df_row = df_positions_z.loc[
                    lambda df: (
                            (df.index.get_level_values('id_position_y') == id_position_y)
                            & (df.index.get_level_values('id_position_z') == id_position_z)
                    )].iloc[0]
                print(f'Update plot with: id:{df_row.id_position} y:{id_position_y}, z_{id_position_z}')

                #lines = points + [diffractogram]
                for line in points:
                    with interactive_output:
                        print(line.axes.get_xlabel(), line.axes.get_ylabel())
                        if 'cell_y__mm' in line.axes.get_xlabel():
                            print(f'{line.axes.get_xlabel()} = {df_row[line.axes.get_xlabel()]}')
                        if 'cell_z__mm' in line.axes.get_ylabel():
                            print(f'{line.axes.get_ylabel()} = {df_row[line.axes.get_ylabel()]}')
                    line.set_data([df_row[line.axes.get_xlabel()]],
                                  [df_row[line.axes.get_ylabel()]])
                cell_line_z.set_xdata([df_row[cell_y__mm], df_row[cell_y__mm]])
                cell_line_y.set_ydata([df_row[cell_z__mm], df_row[cell_z__mm]])


                update_plot_alpha(id_position_y, id_position_z)
                for df, set_alpha, set_color in zip(
                        [df_positions_y, df_positions_z, df_scans_y, df_scans_z],
                        [True, True, True, True],
                        [True, True, True, True],
                ):
                    for index, row in df.iterrows():
                        #display(row.alpha)
                        for plot in row.ax_plot_objects:
                            #display(plot)
                            #if isinstance(plot, list):
                            #    if len(plot) > 1:
                            #        print('Not all plots considered for alpha - recheck')
                            plot[0].set_alpha(row.alpha) if set_alpha and 'alpha' in row.index else ''
                            plot[0].set_color(row.color_line) if set_color and 'color_line' in row.index else ''
                            plot[0].set_zorder(row.zorder) if 'zorder' in row.index else ''
                            #else:
                            #    print('Not all plots considered for alpha - recheck')

                print('Done')
            fig.canvas.draw()

        # points in top graphs
        points = []
        for ax_n, ax in enumerate([ax_cell, ax_ylinescan_waxs, ax_ylinescan_xrf, ax_zlinescan_waxs, ax_zlinescan_xrf]):
            point, = ax.plot([0], [0], color='orange', marker='o', linestyle='')
            points += [point]
        cell_line_z, = ax_cell.plot([0, 0],
                                    [df_positions_selected[cell_z__mm].min(), df_positions_selected[cell_z__mm].max()],
                                    linestyle='-',
                                    color='orange')
        cell_line_y, = ax_cell.plot([df_positions_selected[cell_y__mm].min(), df_positions_selected[cell_y__mm].max()],
                                    [0, 0],
                                    linestyle='-',
                                    color='orange')
        update_plot()

        slider_select_position_y.observe(update_plot, 'value')
        slider_select_position_z.observe(update_plot, 'value')

        plt.show()
        display(widgets.VBox([slider_select_position_y, slider_select_position_z, interactive_output]))

        return df_positions_z, df_positions_y


def mesh_maps(
        id_sample: str,
        self=None,
        name_scan: Optional[str] = None,
        id_scan: Optional[int] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        other_cols: Optional[list] = None,
        discard_default_value: float = np.nan,
        export_plot=False,
        interactive_raw_data=False,
        title_add='',
        plot_style: Optional[dict] = None,
        set_title: bool = True,
        switch_x_y=False,
        data_manipulation: Optional[callable] = None,
        discard_col: Optional[str] = None,
        add_text_labels: Optional[list] = None,
        export_folder='08_mesh_maps',
        fig_number=None,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        **kwargs,
):
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_'+name_peak_base for name_peak_base in analysis_parameters.dict_waxs_peak_integration.keys()]  # analysis_parameters.dict_waxs_peak_integration.keys()
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_'+name_peak_base for name_peak_base in analysis_parameters.dict_xrf_peak_integration.keys()] #['fx_det0_Ir64'] # analysis_parameters.dict_xrf_peak_integration.keys()  #
    if other_cols is None:
        other_cols= []
    xrf_name_peaks = xrf_name_peaks + other_cols
    xrf_waxs_cols = [*xrf_name_peaks, *waxs_name_peaks]

    if self is None:
        self = esrf_data.h5Data()
        self.load_stored_processed_data()

    if name_scan is not None and id_scan is None:
        id_scan = self.name_scan_to_id_scan(
            id_sample=id_sample,
            name_scan=name_scan,
        )
    elif name_scan is None and id_scan is None:
        raise ValueError('name_scan / id_scan, one must not be None.')
    """
    self.add_sample_data(
        id_sample=id_sample,
        print_choice_origin=False,
        include_name_scan=[name_scan],
        include_raw_data=False
    )
    id_scan = self.name_scan_to_id_scan(id_sample, name_scan)
    self.integrate_waxs_peaks(
        id_scan=id_scan,
        id_sample=id_sample,
        print_discard_message=False,
        store_results_to_h5=False,
    )
    """

    n_axs = len(xrf_name_peaks) + len(waxs_name_peaks)  # + 1
    height_ratios = [1., ] * len(xrf_name_peaks) + [1., ] * len(waxs_name_peaks)  # + [0.3]

    if interactive_raw_data:
        n_axs += 2  # one as spacer
        height_ratios += [1, 1]

    # data
    selector_df_position = self.selector_df_positions(id_sample, id_scan)
    df_positions_meshes = self.df_positions.loc[selector_df_position].reset_index().set_index(
        ['id_sample', 'id_scan', 'id_position_z', 'id_position_y']).sort_index()

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='singleColumn',
            add_margins={'left': 0.3, 'right': 1, 'top': 1},
            add_margins_between_subplots={'hspace': 2},
            increase_fig_height=max([int(n_axs / 2.5), 1.5]),
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()

        gs = gridspec.GridSpec(
            n_axs,
            1,
            height_ratios=height_ratios,
        )
        n_plot_label = 0
        ax_all_empty = plot.add_empty_subplot(fig, gs[:, :])

        axs = []
        nth_ax = 0
        for n, name_peak in enumerate(xrf_name_peaks):
            ax = fig.add_subplot(
                gs[nth_ax+n],
                sharex=axs[0] if len(axs) > 0 else None,
                sharey=axs[0] if len(axs) > 0 else None,
            )
            plot_mesh_map(
                self,
                id_sample=id_sample,
                id_scan=id_scan,
                z_col=name_peak,  # 'fx_det0_norm_integrate_'+name_peak_base,
                material='Ir',
                cmap=cmc.batlow,  # 'viridis',
                df_positions_meshes=df_positions_meshes,
                switch_x_y=switch_x_y,
                data_manipulation=data_manipulation,
                discard_col=discard_col,
                add_text_labels=add_text_labels,
                **kwargs
            )
            axs += [ax]
            n_plot_label = add_plot_label(
                ax,
                n_plot_label,
                x_offset=plot_label_x_offset,
                y_offset=plot_label_y_offset,
            )
        nth_ax = len(axs) # + 1  # spacer
        for n, name_peak in enumerate(waxs_name_peaks):
            print('ko', n)
            ax = fig.add_subplot(
                gs[nth_ax+n],
                sharex=axs[0] if len(axs) > 0 else None,
                sharey=axs[0] if len(axs) > 0 else None,
            )
            self.plot_mesh_map_waxs(
                id_sample=id_sample,
                id_scan=id_scan,
                #name_peak_base=name_peak_base,
                name_peak=name_peak,
                discard_default_value=discard_default_value,
                cmap=cmc.batlow,#'viridis',
                df_positions_meshes=df_positions_meshes,
                switch_x_y=switch_x_y,
                data_manipulation=data_manipulation,
                discard_col=discard_col,
                add_text_labels=add_text_labels,
                **kwargs
            )
            axs += [ax]
            n_plot_label = add_plot_label(
                ax,
                n_plot_label, 
                x_offset=plot_label_x_offset,
                y_offset=plot_label_y_offset,
            )
        nth_ax = len(axs) + 1  # spacer

        #ax_all_empty.set_ylabel(label_z_cell__mm if not switch_x_y else label_y_cell__mm)#axs[0].get_ylabel())
        for ax in axs:
            #ax.set_ylabel('')
            ax.set_ylabel(label_z_cell__mm if not switch_x_y else label_y_cell__mm)

        fig.align_ylabels(axs)#ä+[ax_all_empty])
        axs[-1].set_xlabel(label_y_cell__mm if not switch_x_y else label_z_cell__mm)
        for ax in axs[:-1]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')

        try:
            env_params = analysis_parameters.df_assign_id_scan__envChange.loc[lambda df: (
                    (df.index.get_level_values('id_sample') == id_sample)
                    & (df.index.get_level_values('id_scan_change') <= id_scan)
            )].iloc[-1]

            env_state = [''.join(val) for val in env_params.sort_index().loc[lambda df: df.index != 'stab'].reset_index().values]
        except IndexError:
            env_state = ['unknown']

        export_and_set_title(
            title=f'amesh_{id_sample}_{id_scan}_{"__".join(env_state)}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )

        if interactive_raw_data:

            cell_ys = df_positions_meshes.groupby('id_position_y').cell_y_round__mm.first()
            cell_ys_id = cell_ys.index.values
            cell_ys_val = cell_ys.values
            cell_zs = df_positions_meshes.groupby('id_position_z').cell_z_round__mm.first()
            cell_zs_id = cell_zs.index.values
            cell_zs_val = cell_zs.values

            # Plots
            def make_ax_interactive_peak(remake=False):
                if remake:
                    # delete first
                    fig.delaxes(get_ax_interactive_peak())
                with plt.rc_context(plot.get_style(**plot_style)):
                    return fig.add_subplot(gs[len(axs)+1, 0],)

            def get_ax_interactive_peak():
                return fig.axes[-1]

            make_ax_interactive_peak(remake=False)
            #ax_interactive_peak =

            points = []
            for ax in axs:
                point, = ax.plot(
                    [], [],
                    color='tab:orange',
                    marker='o',
                )
                points += [point]

            # Widgets
            interactive_out = widgets.Output()

            dropdown_column = widgets.Dropdown(
                options=xrf_waxs_cols,
                value=xrf_waxs_cols[0],
                description='xrf_waxs_col:',
                disabled=False,
            )

            slider_cell_y = widgets.IntSlider(
                value=0,
                min=0,
                max=len(cell_ys_id) - 1,
                step=1,
                description='cell_y__mm:',
                disabled=False,
                continuous_update=False,
                orientation='horizontal',
                readout=True,
                readout_format='d'
            )
            slider_cell_y_readout = widgets.Output()
            with slider_cell_y_readout:
                print(cell_ys_val[0])

            slider_cell_z = widgets.IntSlider(
                value=0,
                min=0,
                max=len(cell_zs_id) - 1,
                step=1,
                description='cell_z__mm:',
                continuous_update=False,
                orientation='horizontal',
                readout=True,
                readout_format='d'
            )
            slider_cell_z_readout = widgets.Output()
            with slider_cell_z_readout:
                print(cell_zs_val[0])

            floatslider_ylim = widgets.FloatLogSlider(
                value=10,
                base=10,
                min=-1,  # min exponent of base
                max=20,  # max exponent of base
                step=0.2,  # exponent step
                description='Peak ylim_max'
            )

            def on_dropdown_column(col):
                update_plot()
            dropdown_column.observe(on_dropdown_column, 'value')

            def on_slider_cell_y(n_cell_y):
                with slider_cell_y_readout:
                    clear_output()
                    print('y: ', cell_ys_val[n_cell_y.new])
                update_plot()
            slider_cell_y.observe(on_slider_cell_y, 'value')

            def on_slider_cell_z(n_cell_z):
                with slider_cell_z_readout:
                    clear_output()
                    print('z: ', cell_zs_val[n_cell_z.new])
                update_plot()

            slider_cell_z.observe(on_slider_cell_z, 'value')

            def on_floatslider_ylim(ylim_max):
                get_ax_interactive_peak().set_ylim([0, ylim_max.new])
                #fig.canvas.draw()
            floatslider_ylim.observe(on_floatslider_ylim, 'value')

            def update_plot():
                with interactive_out:
                    clear_output()
                    print('Loading ...')
                df_mesh_data_selected = df_positions_meshes.loc[
                    lambda df: ((df.index.get_level_values('id_position_y') == cell_ys_id[slider_cell_y.value])
                                & (df.index.get_level_values('id_position_z') == cell_zs_id[slider_cell_z.value])
                                )]

                if dropdown_column.value in xrf_name_peaks:
                    which_waxs_xrf = 'xrf'
                elif dropdown_column.value in waxs_name_peaks:
                    which_waxs_xrf = 'waxs'

                x_col = 'E_xrf__keV' if which_waxs_xrf == 'xrf' else 'q__A^-1'
                y_col = 'fx_det0_norm' if which_waxs_xrf == 'xrf' else 'intensity'
                #id_sample = df_mesh_data_selected.index.get_level_values('id_sample')[0]
                #id_scan = df_mesh_data_selected.index.get_level_values('id_scan')[0]
                id_position = [df_mesh_data_selected.id_position.values[0]]

                with interactive_out:
                    print(f'id_sample {id_sample}, id_scan {id_scan}, id_position {id_position},')

                self.load_raw_data(
                    id_sample=id_sample,
                    id_scan=id_scan,
                    id_position=id_position,
                    which_waxs_xrf=which_waxs_xrf,
                )
                df_mesh_data_row = self.df_positions.loc[(id_sample, id_scan, id_position)].iloc[0]

                dict_peaks = analysis_parameters.dict_xrf_peak_integration if which_waxs_xrf == 'xrf' else analysis_parameters.dict_waxs_peak_integration

                name_peak = dropdown_column.value.split('_integrate_')[1]
                if 'peak_range' in dict_peaks[name_peak]:
                    xlim = [lim*margin for lim, margin in zip(dict_peaks[name_peak]['peak_range'], [0.8, 1.2])]
                elif 'peak_part_range' in dict_peaks[name_peak]:
                    xlim = [lim*margin for lim, margin in zip(dict_peaks[name_peak]['peak_part_range'], [0.8, 1.2])]
                else:
                    xlim=[0, max(df_mesh_data_row[x_col])]
                selector_peak = ((xlim[0] < df_mesh_data_row[x_col])
                                 & ( df_mesh_data_row[x_col] < xlim[1]))


                # peak
                ax_interactive_peak = make_ax_interactive_peak(remake=True)
                ax_interactive_peak.set_xlabel(label_q_per_angstrom)
                ax_interactive_peak.set_ylabel(label_intensity(au=True))
                ax_interactive_peak.plot(
                    df_mesh_data_row[x_col][selector_peak],
                    df_mesh_data_row[y_col][selector_peak],
                    color='tab:orange',
                    linewidth=1,
                )
                esrf_data.apply_integrate_peaks(
                    df_mesh_data_row,
                    x_col=x_col,
                    y_col=y_col,
                    methods={key: value for
                             key, value in {
                                 **analysis_parameters.dict_waxs_peak_integration,
                                 **analysis_parameters.dict_xrf_peak_integration
                             }.items()
                             if key in dropdown_column.value},
                    display_result=True,
                    ax_display=ax_interactive_peak,
                    ax_plot_style=plot_style,
                    print_discard_message=True,
                    print_info=True,
                )
                with plt.rc_context(plot.get_style(**plot_style)):
                    ax_interactive_peak.legend(fontsize=3)


                point_coordinates = [
                    df_mesh_data_selected.cell_y_round__mm.values,
                    df_mesh_data_selected.cell_z_round__mm.values,
                ]
                for point in points:
                    point.set_data(*point_coordinates)

                #ax_interactive.autoscale()  # doesnt work
                #ax_interactive_full.set_xlim([0, df_mesh_data_row[x_col].max()])
                #ax_interactive_full.set_ylim([0, df_mesh_data_row[y_col].max()])

                ax_interactive_peak.set_xlim(xlim)
                #ax_interactive_peak.set_ylim([0, df_mesh_data_row[y_col][selector_peak].max()])
                #floatslider_ylim.max = df_mesh_data_row[y_col].max()
                fig.canvas.draw()

                with interactive_out:
                    clear_output()
                    print('Done')
                    # display(df_mesh_data_row)
                    # print((df_mesh_data_row[x_col]),(df_mesh_data_row[y_col]),)

                    # print(line_raw_data.get_data())
            update_plot()


        plt.show()

        if interactive_raw_data:
            display(
                widgets.VBox([
                    widgets.HBox([
                        dropdown_column,
                        widgets.HBox([
                            slider_cell_y,
                            slider_cell_y_readout, ]),
                        widgets.HBox([
                            slider_cell_z,
                            slider_cell_z_readout, ]),
                        floatslider_ylim,
                    ]),
                    interactive_out,
                ]),
            )
    return axs

def waxs_diffractogram(
        sample_scan_positions,
        sample_ignore_motors=None
):
    d = esrf_data.h5Data()
    for id_sample, scan_positions in sample_scan_positions.items():
        d.add_sample_data(
            id_sample=id_sample,
            print_choice_origin=False,
            include_name_scan=scan_positions.keys()
        )
    if sample_ignore_motors is not None:
        for id_sample, ignore_motors in sample_ignore_motors.items():
            d.calculate_cell_coordinates(id_sample=id_sample, ignore_motors=ignore_motors)

    selector_sample_scan_positions = d.selector_sample_scan_positions(sample_scan_positions)
    df_positions_selected = d.df_positions.loc[selector_sample_scan_positions].copy()

    with plt.rc_context(plot.get_style(
            style='singleColumn',
            add_margins={'left': 0.3, },  # 'top': 0.3},
            increase_fig_height=1.5,
            interactive=True,
    )):
        fig = plt.figure()
        gs = gridspec.GridSpec(2, 1, height_ratios=[2, 1])
        ax_diffract = fig.add_subplot(gs[0, 0])

        df_positions_selected.dataset \
            .add_column(
                'label',
                values=
                    df_positions_selected.index.get_level_values('id_sample').astype(str)
                    + ', ' + df_positions_selected.join(d.df_scans.name_scan).name_scan
                    + ', ' + df_positions_selected.index.get_level_values('id_position').astype(str)) \
            .plot(
                x_col='q__A^-1',
                y_col='intensity',
                ax=ax_diffract,
            )
        ax_diffract.legend()

        plot_waxs_lit(
            gs_select=gs[1, 0],
            fig=fig,
            ax_diffract=ax_diffract,
        )

        plt.show()

    return d


def linescans_prepare_data(
    print_scans_aggregation_report=True
):

    self = esrf_data.h5Data()
    self.load_stored_processed_data()

    # calculate land_channel
    self.df_scans['land_channel'] = pd.cut(self.df_scans.cell_y__mm, bins=analysis_parameters.dict_land_channel['bins'],
                                           labels=analysis_parameters.dict_land_channel['labels'])

    # transfer timestamp do df_positions  -> done during add_sample
    #self.df_positions = self.df_positions.join(
    #    pd.to_datetime(self.df_scans.t_start__timestamp).rename('t_start_scan__timestamp'),
    #    on=['id_sample', 'id_scan']).assign(
    #    Timestamp=lambda df: df.t_start_scan__timestamp + pd.to_timedelta(df.t_abs__min, unit='s'))

    # Problem for X1w somehow cell_y__mm little noise in value, why??
    self.df_scans.loc[:, 'cell_y_round__mm'] = self.df_scans.loc[:, 'cell_y__mm'].astype(float).round(2)

    df_scans_ascan = self.df_scans.join(
        self.df_scans.loc[lambda df: df.title.str.contains('ascan h1tz')].title.str.split(' ', expand=True) \
            .rename(columns={
            0: 'scan_type',
            1: 'scan_motor',
            2: 'pos_start__mm',
            3: 'pos_end__mm',
            4: 'n_points',
            5: 't_record_per_step__s'
        }) \
            .assign(pos_distance__mm=lambda df: df['pos_end__mm'].astype(float) - df['pos_start__mm'].astype(float))
    )

    average_cols = ['id_sample', 'cell_y_round__mm', ]  # 'cell_y__mm'

    df_linescans = plot.aggregate_list_unique(
        df_scans_ascan,
        on=average_cols,
        cols_first_value=(df_scans_ascan.groupby(average_cols).nunique() <= 1).all().loc[
            lambda val: val].index.tolist(),
        print_report=print_scans_aggregation_report,
    )

    df_linescans.loc[:, 'count_scans'] = df_scans_ascan.reset_index().groupby(average_cols).id_scan.count().values

    return self, df_linescans


def plot_env_time(
        fig,
        self,
        id_sample,
        ax_Temp: Optional[matplotlib.axes.Axes] = None,
        ax_Gas: Optional[matplotlib.axes.Axes] = None,
        ax_ec_pot: Optional[matplotlib.axes.Axes] = None,
        ax_ec_cur: Optional[matplotlib.axes.Axes] = None,
        tlim: Optional[list] = None,
        ax_Gas_legend: Optional[dict] = None
):
    axs=[]
    # Temperature
    if ax_Temp is not None:
        axs += [ax_Temp]
        df_linescan_Temp = self.df_data_Temp.loc[
            lambda df: df.index.get_level_values('id_sample') == id_sample].copy()

        for electrode, color in zip(['Anode', 'Cathode'], [color_ACL, color_CCL]):
            ax_Temp.scatter(
                't_abs__min',
                'T__degC',
                data=df_linescan_Temp.loc[lambda df: df.index.get_level_values('electrode') == electrode],
                label=electrode,
                color=color,
                #linestyle='',
                #marker='.',
                #markersize=0.2,
                s=0.2,
            )
        ax_Temp.legend(fontsize=6, ncols=2, markerscale=3)
        ax_Temp.set_ylabel('$T$ / °C')
    # Gas
    if ax_Gas is not None:
        axs += [ax_Gas]
        """
        df_linescans_gas_data = self.df_positions.join(self.df_scans.loc[:, ['Cathode_gas_type', 'Cathode_gas_flowrate__mL_min',]])[['Timestamp', 'Cathode_gas_type', 'Cathode_gas_flowrate__mL_min',]]
    
        df_color_gas = pd.Series({
            'air': 'tab:blue',
            'N2': 'tab:cyan',
            'H2N2': 'tab:red',
            np.nan: 'tab:grey'
        }, name='color')
    
        df_linescans_gas = self.df_scans.loc[
            lambda df: df.index.get_level_values('id_sample')==id_sample, 
            ['Cathode_gas_type', 'Cathode_gas_flowrate__mL_min',]
        ].join(df_color_gas, on='Cathode_gas_type').copy()
    
    
    
        df_linescans_gas.dataset\
            .add_column('label', values=df_linescans_gas.Cathode_gas_type, rowindexer_first_of_group='Cathode_gas_type')\
            .plot(
                x_col='t_abs__min',
                y_col='Cathode_gas_flowrate__mL_min',
                data=df_linescans_gas_data,
                ax=ax_Gas
            )
        """

        # Gas V2 separate from id_scan
        df_gas = self.df_gas_events\
            .loc[lambda df: df.index.get_level_values('id_sample') == id_sample]\
            .assign(t_abs_end__min=lambda df: df.t_abs__min.shift(-1)) \
            .copy()
        if tlim is not None:
            df_gas = df_gas\
                .loc[lambda df: (
                    (df.t_abs__min < max(tlim))
                    & (df.t_abs_end__min > min(tlim))
                )]

        df_gas_data_end = df_gas.copy()
        df_gas_data_start = df_gas.copy()
        df_gas.loc[:, 'id_gas_data'] = 1
        df_gas_data_end.loc[:, 'id_gas_data'] = 2
        df_gas_data_start.loc[:, 'id_gas_data'] = 0

        #df_gas_data_end.loc[:, ['Timestamp', 'Timestamp_str']] = df_gas.loc[:,
        #                                                         ['Timestamp', 'Timestamp_str']].shift(-1)
        df_gas_data_end.loc[:, 't_abs__min'] = df_gas_data_end.t_abs_end__min#esrf_data.timesync(df_gas_data_end, time_col='Timestamp')
        #df_gas_data_start.loc[:, ['flowrate__mL_min']] = df_gas.loc[:, ['flowrate__mL_min']].shift(1)
        df_gas_data_start.loc[:, 'flowrate__mL_min'] = df_gas.loc[:, 'flowrate__mL_min'].shift(1)


        df_gas_data = pd.concat([
            df_gas_data_start,
            df_gas,
            df_gas_data_end,
        ]) \
            .iloc[1:] \
            .set_index('id_gas_data', append=True) \
            .sort_index()

        #display(df_gas_data)

        #display(df_gas)
        #display(df_gas_data)
        df_gas = df_gas.join(df_gas_style, on='gas')
        df_gas.dataset.add_column('label', values=df_gas.gas_label, rowindexer_first_of_group='gas') \
            .plot(
            x_col='t_abs__min',
            y_col='flowrate__mL_min',
            data=df_gas_data,
            ax=ax_Gas,
            # linewidth=0.1,
        )

        ax_Gas_legend = tools.get_default_dict(
            dict_default=dict(
                ylim=[-20, 120],
                loc=None, #"upper left",
                bbox_to_anchor=None, # [0.02, 0.99],
                fontsize=6,
                ncols=3,
            ),
            dict_user=ax_Gas_legend
        )

        ax_Gas.set_ylim(ax_Gas_legend['ylim'])
        ax_Gas_legend.pop('ylim')
        ax_Gas.legend( **ax_Gas_legend)

        # label in two lines?
        label_2lines = tools.get_ax_height_inch(ax=ax_Gas) <= 0.8
        ax_Gas.set_ylabel(label_cathode_gas_flow.replace(' / ', ' /\n') if label_2lines else label_cathode_gas_flow)

        ax_Gas.set_yticks([0, 100])

    # Electrochemistry
    if ax_ec_pot is not None or ax_ec_cur is not None:
        df_exp_ec = self.ec.exp_ec.loc[lambda df:
        ((df.index.get_level_values('id_sample') == id_sample)
         & (df.executed)
         )].copy()
        df_data_ec = self.ec.data_ec.loc[lambda df: (
            (df.index.get_level_values('id_sample') == id_sample)
        )].copy()
        if tlim is not None:
            df_data_ec = df_data_ec\
                .loc[lambda df: (
                    (df.t_abs__min < max(tlim))
                    & (df.t_abs__min > min(tlim))
                )]
            df_exp_ec = df_exp_ec.loc[df_data_ec.reset_index('id_data_ec').index.drop_duplicates()]

        if ax_ec_pot is not None:
            axs += [ax_ec_pot]
            df_exp_ec.dataset.plot(
                x_col='t_abs__min',
                y_col='E_cell__V',
                data=df_data_ec,
                ax=ax_ec_pot,
                color='tab:grey',
                label='',
            )
            ax_ec_pot.set_ylabel(r'$E_\mathrm{cell}$ / V')
        if ax_ec_cur is not None:
            if ax_ec_pot is None:
                axs += [ax_ec_cur] # only add if not already pot added
            df_exp_ec.dataset.plot(
                x_col='t_abs__min',
                y_col='j_geo__A_cm2',
                data=df_data_ec,
                ax=ax_ec_cur,
                color='tab:blue',
                label='',
            )
            label_2lines = tools.get_ax_height_inch(ax=ax_Gas) <= 0.8
            ax_ec_cur.set_ylabel(label_ec_cur.replace(' / ', ' /\n') if label_2lines else label_ec_cur)

        r"""
        if ax_ec_pot is not None and ax_ec_cur is not None:
            ax_ec_pot.legend(
                fontsize=4,
                handles=[
                    plot.legend_handle_line(color='tab:grey'),
                    plot.legend_handle_line(color='tab:blue'),
                ],
                labels=[
                    '$E_{\mathrm{cell}}$/V',
                    label_ec_cur]
            )
        """
        #elif ax_ec_pot is not None:
        #    ax_ec_pot.legend()
        #elif ax_ec_cur is not None:
        #    ax_ec_cur.legend()
    #elif ax_ec_pot is not None or ax_ec_cur is not None:
    #    raise NotImplementedError('only pot or cur not implmented')

    for ax in axs[:-1]:#[ax_ec_pot, ax_Temp, ax_Gas,]:
        plt.setp(ax.get_xticklabels(), visible=False)


def linescans_overview(
        id_sample: str,
        self: Optional[pd.DataFrame]=None,
        df_linescans: Optional[pd.DataFrame]=None,
        land_channel_positions: Optional[list]=None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        other_cols: Optional[list] = None,
        exclude_discarded_value: bool = True,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,  # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        dict_norm_default: Optional[dict] = None, #dict(vmin=0, vmax=2e9),
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        spacer_between_land_channel=False,
        interactive_raw_data=False,
        set_title=True,
        export_plot=False,
        title_add='',
        plot_style: Optional[dict] = None,
        t_linescan_lims=None,
        add_ax_id_scan=True,
        export_folder='08_linescans',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
):
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_'+name_peak for name_peak in analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_'+name_peak for name_peak in analysis_parameters.dict_xrf_peak_integration.keys()] #['fx_det0_Ir64']
    if other_cols is None:
        other_cols = []
    xrf_waxs_cols = xrf_name_peaks  + list(waxs_name_peaks)  + other_cols #+ ['spacer']

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if interactive_raw_data:
        if not isinstance(land_channel_positions, list):
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be given')
        if len(land_channel_positions) != 1:
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be of length 1')

    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
    )].copy()
    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]

    # plot
    df_linescans_sample = df_linescans_selected.loc[
        lambda df: df.index.get_level_values('id_sample') == id_sample].copy()

    land_channel_positions = df_linescans_sample.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')
    n_ax___xrf_waxs = ((len([col for col in xrf_waxs_cols if col != 'spacer'])
                        + (1 if spacer_between_land_channel else 0)) * len(land_channel_positions)
                       + (len([col for col in xrf_waxs_cols if col == 'spacer'])
                         + (1 if spacer_between_land_channel else 0))
                       )
    n_ax__env = sum([True, True, True, add_ax_id_scan])  # temp, gas, EC, id_scan
    n_axs = n_ax__env + n_ax___xrf_waxs + (2 if interactive_raw_data else 0)
    axs_height_ratios = [1, ] * n_axs if not interactive_raw_data else [1, ] * (n_axs-2) + [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 0.3, 'top': 0.5, 'right': 1},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 2},
            increase_fig_height=n_axs / 3.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            n_axs, 4,
            width_ratios=[0.6, 0.4, 0.01, 0.1],
            height_ratios=axs_height_ratios,
        )

        axs = []

        # env_plots
        ax_Temp = fig.add_subplot(gs[len(axs), :2], sharex=axs[0] if len(axs) > 0 else None)
        axs += [ax_Temp]
        ax_Gas = fig.add_subplot(gs[len(axs), :2], sharex=axs[0])
        axs += [ax_Gas]
        ax_ec_pot = fig.add_subplot(gs[len(axs), :2], sharex=axs[0])
        axs += [ax_ec_pot]
        ax_ec_cur = ax_ec_pot.twinx()  # fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        # axs+=[ax_ec_cur]
        plot_env_time(
            fig,
            self,
            id_sample,
            ax_Temp,
            ax_Gas,
            ax_ec_pot,
            ax_ec_cur,
            tlim=t_linescan_lims,
            ax_Gas_legend=ax_Gas_legend,
        )

        # id_scan
        if add_ax_id_scan:
            ax_id_scan = fig.add_subplot(gs[len(axs), :2], sharex=axs[0])
            axs += [ax_id_scan]
        # add plot for each sample

        # xrf_waxs_col
        """
        for xrf_waxs_col in xrf_waxs_cols:
            if xrf_waxs_col == 'spacer':
                ax = plot.add_empty_subplot(fig, gs[len(axs), 0])
                axs += [ax]
                continue
            # create a single norm to be shared across all images
            norm = mcolors.Normalize(**dict_norm)

            for n, (index, row) in enumerate(df_linescans_sample.iterrows()):
        """
        #ax_all_empty = plot.add_empty_subplot(fig, gs[len(axs):, :2])
        dict_scatters = {}
        for n, (index, row) in enumerate(df_linescans_sample.iterrows()):
            if spacer_between_land_channel:
                ax = plot.add_empty_subplot(fig, gs[len(axs), :2])
                axs += [ax]
            ax_lc_title = plot.add_empty_subplot(fig, gs[len(axs), 3])
            ax_lc_title.text(
                0.5, 0.9, '\n'.join(df_linescans_sample.loc[index, 'land_channel'].split('_')),
                horizontalalignment='left',
                verticalalignment='top',
                transform=ax_lc_title.transAxes,
                fontsize=8,
            )

            # id_scans = df_linescans_sample.loc[index, 'id_scan']
            df_linescan_data = self.df_positions.loc[lambda df: (
                    (df.index.get_level_values('id_sample') == id_sample)
                    # &(df.index.get_level_values('id_scan').isin(id_scans))
                    # &(df.cell_y__mm.astype(float).round(2) == index[1])
                    & (df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round) ==
                       (
                           row.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round)
                           if isinstance(row.cell_y__mm, float)
                           else np.round(row.cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round)
                       )
                       )
            )].reset_index().set_index(['id_sample', 'cell_y__mm', 'id_scan', 'id_position'])

            all_id_scans = self.df_positions\
                .loc[lambda df: df.index.get_level_values('id_sample') == id_sample]\
                .index.get_level_values('id_scan')
            all_t_abs__min = (self.df_positions\
                .loc[lambda df: df.index.get_level_values('id_sample' )== id_sample]\
                .t_abs__min)
            selected_id_scans = df_linescan_data.index.get_level_values('id_scan')
            not_selected = ~all_id_scans.isin(selected_id_scans)
            if add_ax_id_scan:
                ax_id_scan.scatter(
                    all_t_abs__min[not_selected],
                    all_id_scans[not_selected],
                    color='tab:red',
                    s=0.5,
                    label=f'excluded id_scans of {id_sample}',
                )
                ax_id_scan.scatter(
                    df_linescan_data.t_abs__min.values,
                    selected_id_scans,
                    color='tab:blue',
                    s=0.5,
                    label=f'id_scans of {id_sample}',
                )
                ax_id_scan.legend()

            for xrf_waxs_col in xrf_waxs_cols:
                if dict_norm_default is not None:
                    dict_norm = dict_norm_default
                else:
                    row_h5_data_columns = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
                    if not np.isnan(row_h5_data_columns.cmap_min):
                        dict_norm = dict(
                            vmin=row_h5_data_columns.cmap_min,
                            vmax=row_h5_data_columns.cmap_max
                        )
                    else:
                        dict_norm = dict(
                            vmin=df_linescan_data[xrf_waxs_col].min(),
                            vmax=df_linescan_data[xrf_waxs_col].max()
                        )

                if xrf_waxs_col == 'spacer':
                    ax = plot.add_empty_subplot(fig, gs[len(axs), :2])
                    axs += [ax]
                    continue
                # create a single norm to be shared across all images
                norm = mcolors.Normalize(**dict_norm)

                ax = fig.add_subplot(gs[len(axs), :2], sharex=axs[0])# if len(axs) > 0 else None)
                axs += [ax]
                df_linescans_sample.loc[index, 'ax_col'] = ax
                # ax.set_title(df_linescans_sample.loc[index, 'land_channel'])
                ax.text(
                    0.99, 0.9, label_element(xrf_waxs_col), #xrf_waxs_col.split('_integrate_')[1], #df_linescans_sample.loc[index, 'land_channel'],
                    horizontalalignment='right',
                    verticalalignment='top',
                    transform=ax.transAxes,
                    fontsize=8,
                )

                # Scatter plot on the axis
                discard_col = (xrf_waxs_col.split('_param')[0]  # split support of _param columns
                                         +'_discard')
                if exclude_discarded_value and discard_col in df_linescan_data.columns:
                    df_linescan_data_plot = df_linescan_data.loc[
                        lambda df: ~(df[discard_col].replace(to_replace=np.nan, value=0).astype(int) == 1)].copy()
                else:
                    df_linescan_data_plot = df_linescan_data.copy()
                scatter = ax.scatter(
                    't_abs__min',
                    'cell_z__mm',
                    c=xrf_waxs_col,
                    data=df_linescan_data_plot,
                    cmap=cmc.batlow,#'viridis',
                    s=0.5,
                    norm=norm,
                )
                #if xrf_waxs_col not in dict_scatters.keys():
                #    dict_scatters[xrf_waxs_col] = []

                # Add colorbar to the figure and link it to the scatter
                cax = fig.add_subplot(gs[len(axs)-1, 2], )
                cbar = fig.colorbar(scatter, ax=axs, cax=cax)

                #dict_scatters[xrf_waxs_col] += [scatter]


                if cell_z_lim is not None:
                    ax.set_ylim(cell_z_lim)

                ax.set_ylabel(label_z_cell__mm)

        """ # doesnt work like this cbar requires axs=axs argument
        def sync_cmaps(changed_image):
            for xrf_waxs_col, scatters in dict_scatters.items():
                for scatter in scatters:
                    if changed_image.get_cmap() != scatter.get_cmap():
                        scatter.set_cmap(changed_image.get_cmap())

        for xrf_waxs_col, scatters in dict_scatters.items():
            for scatter in scatters:
                scatter.callbacks.connect('changed', sync_cmaps)
        """

        for ax in axs[:-1]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')
        axs[-1].set_xlabel('$t$ / s')

        if t_linescan_lims is None:
            # take t_linescan_lims from xrf linescan data only
            t_linescan_lims = axs[-1].get_xlim()
        axs[0].set_xlim(t_linescan_lims)

        plot.add_plot_labels(axs)

        export_and_set_title(
            title=f'{id_sample}_{"_".join([str(pos) for pos in land_channel_positions])}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )

        if interactive_raw_data:
            id_scans = df_linescan_data.index.get_level_values('id_scan').unique()

            # Plots
            axs_waxs_xrf = axs[n_ax__env:]
            ax_interactive_full = fig.add_subplot(gs[len(axs)+1, 0], )
            axs += [ax_interactive_full]

            def make_ax_interactive_peak(remake=False):
                if remake:
                    # delete first
                    fig.delaxes(get_ax_interactive_peak())
                with plt.rc_context(plot.get_style(**plot_style)):
                    return fig.add_subplot(gs[len(axs)+1-1, # +1 spacer, -1 same row as full
                                          1],)

            def get_ax_interactive_peak():
                return fig.axes[-1]

            make_ax_interactive_peak(remake=False)
            #ax_interactive_peak =


            points = []
            for ax in axs_waxs_xrf:
                point, = ax.plot(
                    [], [],
                    color='tab:orange',
                    marker='o',
                )
                points += [point]
            lines = []
            for ax in [ax_interactive_full, ]:  # ax_interactive_peak
                line, = ax.plot(
                    [], [],
                    color='tab:orange',
                    linewidth=1,
                )
                lines += [line]



            # Widgets
            interactive_out = widgets.Output()

            dropdown_column = widgets.Dropdown(
                options=xrf_waxs_cols,
                value=xrf_waxs_cols[0],
                description='xrf_waxs_col:',
                disabled=False,
            )

            slider_id_scan = widgets.IntSlider(
                value=0,
                min=0,
                max=len(id_scans) - 1,
                step=1,
                description='id_scan:',
                disabled=False,
                continuous_update=False,
                orientation='horizontal',
                readout=True,
                readout_format='d'
            )
            slider_id_scan_readout = widgets.Output()
            with slider_id_scan_readout:
                print(id_scans[0])

            interactive_params_change = dict(
                id_positions=df_linescan_data.loc[
                    lambda df: df.index.get_level_values('id_scan') == id_scans[0]].index.get_level_values(
                    'id_position').values
            )
            slider_cell_z = widgets.IntSlider(
                value=0,
                min=0,
                max=len(interactive_params_change['id_positions']),
                step=1,
                description='cell_z__mm:',
                disabled=len(interactive_params_change['id_positions']) == 1,
                continuous_update=False,
                orientation='horizontal',
                readout=True,
                readout_format='d'
            )
            slider_cell_z_readout = widgets.Output()
            with slider_cell_z_readout:
                print('id_position ',interactive_params_change['id_positions'][0])

            floatslider_ylim = widgets.FloatLogSlider(
                value=10,
                base=10,
                min=-1,  # min exponent of base
                max=20,  # max exponent of base
                step=0.2,  # exponent step
                description='Peak ylim_max'
            )
            button_autoscale = widgets.Button(
                description='Autoscale full',
                disabled=False,
                button_style='',  # 'success', 'info', 'warning', 'danger' or ''
                tooltip='Autoscale full',
                icon='check'  # (FontAwesome names without the `fa-` prefix)
            )

            def on_dropdown_column(col):
                update_plot()
            dropdown_column.observe(on_dropdown_column, 'value')

            def on_slider_id_scan(n_id_scan):
                with slider_id_scan_readout:
                    clear_output()
                    print('id_scan ', id_scans[n_id_scan.new])
                interactive_params_change['id_positions'] = df_linescan_data.loc[
                    lambda df: df.index.get_level_values('id_scan') == id_scans[
                        n_id_scan.new]].index.get_level_values('id_position').values
                # slider_cell_z.value = 0
                slider_cell_z.max = len(interactive_params_change['id_positions']) - 1
                slider_cell_z.disabled = len(interactive_params_change['id_positions']) == 1
                update_plot()

            slider_id_scan.observe(on_slider_id_scan, 'value')

            def on_slider_cell_z(n_id_position):
                with slider_cell_z_readout:
                    clear_output()
                    print('id_position ', interactive_params_change['id_positions'][n_id_position.new])
                update_plot()

            slider_cell_z.observe(on_slider_cell_z, 'value')

            def on_floatslider_ylim(ylim_max):
                get_ax_interactive_peak().set_ylim([0, ylim_max.new])
                #fig.canvas.draw()
            floatslider_ylim.observe(on_floatslider_ylim, 'value')

            def on_button_clicked(b=None):
                line_data = lines[0].get_data()
                ax_interactive_full.set_xlim([line_data[0].min(), line_data[0].max()])
                ax_interactive_full.set_ylim([line_data[1].min(), line_data[1].max()])
            button_autoscale.on_click(on_button_clicked)

            def update_plot():
                with interactive_out:
                    clear_output()
                    print('Loading ...')
                df_linescan_data_selected = df_linescan_data.loc[
                    lambda df: ((df.index.get_level_values('id_scan') == id_scans[slider_id_scan.value])
                                & (df.index.get_level_values('id_position') ==
                                   interactive_params_change['id_positions'][slider_cell_z.value])
                                )]

                which_waxs_xrf = 'xrf' if dropdown_column.value.startswith('fx_') else 'waxs'
                x_col = 'E_xrf__keV' if which_waxs_xrf == 'xrf' else 'q__A^-1'
                y_col = 'fx_det0_norm' if which_waxs_xrf == 'xrf' else 'intensity'
                id_sample = df_linescan_data_selected.index.get_level_values('id_sample')[0]
                id_scan = df_linescan_data_selected.index.get_level_values('id_scan')[0]
                id_position = [df_linescan_data_selected.index.get_level_values('id_position')[0]]

                with interactive_out:
                    print(f'id_sample {id_sample}, id_scan {id_scan}, id_position {id_position},')

                self.load_raw_data(
                    id_sample=id_sample,
                    id_scan=id_scan,
                    id_position=id_position,
                    which_waxs_xrf=which_waxs_xrf,
                )
                df_linescan_data_row = self.df_positions.loc[(id_sample, id_scan, id_position)].iloc[0]

                dict_peaks = analysis_parameters.dict_xrf_peak_integration if which_waxs_xrf == 'xrf' else analysis_parameters.dict_waxs_peak_integration
                name_peak = dropdown_column.value.split('_integrate_')[1]
                if 'peak_range' in dict_peaks[name_peak]:
                    xlim = [lim*margin for lim, margin in zip(dict_peaks[name_peak]['peak_range'], [0.8, 1.2])]
                elif 'peak_part_range' in dict_peaks[name_peak]:
                    xlim = [lim*margin for lim, margin in zip(dict_peaks[name_peak]['peak_part_range'], [0.8, 1.2])]
                else:
                    xlim=[0, max(df_linescan_data_row[x_col])]
                selector_peak = ((xlim[0] < df_linescan_data_row[x_col])
                                 & ( df_linescan_data_row[x_col] < xlim[1]))

                #for line, which_ax in zip(lines, ['full', 'peak']):
                # full
                lines[0].set_data(
                    df_linescan_data_row[x_col],
                    df_linescan_data_row[y_col],
                )
                # peak
                #lines[1].set_data(
                #
                #)
                ax_interactive_peak = make_ax_interactive_peak(remake=True)
                ax_interactive_peak.plot(
                    df_linescan_data_row[x_col][selector_peak],
                    df_linescan_data_row[y_col][selector_peak],
                    color='tab:orange',
                    linewidth=1,
                )
                esrf_data.apply_integrate_peaks(
                    df_linescan_data_row,
                    x_col=x_col,
                    y_col=y_col,
                    methods={key: value for
                             key, value in {
                                 **analysis_parameters.dict_waxs_peak_integration,
                                 **analysis_parameters.dict_xrf_peak_integration
                             }.items()
                             if key in dropdown_column.value},
                    display_result=True,
                    ax_display=ax_interactive_peak,
                    ax_plot_style=plot_style,
                    print_discard_message=True,
                    print_info=True,
                )
                with plt.rc_context(plot.get_style(**plot_style)):
                    ax_interactive_peak.legend(fontsize=3)


                point_coordinates = [
                    df_linescan_data_selected['t_abs__min'].values,
                    df_linescan_data_selected['cell_z__mm'].values,
                ]
                for point in points:
                    point.set_data(*point_coordinates)

                #ax_interactive.autoscale()  # doesnt work
                #ax_interactive_full.set_xlim([0, df_linescan_data_row[x_col].max()])
                #ax_interactive_full.set_ylim([0, df_linescan_data_row[y_col].max()])

                ax_interactive_peak.set_xlim(xlim)
                #ax_interactive_peak.set_ylim([0, df_linescan_data_row[y_col][selector_peak].max()])
                #floatslider_ylim.max = df_linescan_data_row[y_col].max()
                fig.canvas.draw()

                with interactive_out:
                    clear_output()
                    print('Done')
                    # display(df_linescan_data_row)
                    # print((df_linescan_data_row[x_col]),(df_linescan_data_row[y_col]),)

                    # print(line_raw_data.get_data())
            update_plot()
            on_button_clicked()

        plt.show()

        if interactive_raw_data:
            display(
                widgets.VBox([
                    widgets.HBox([
                        dropdown_column,
                        widgets.HBox([
                            slider_id_scan,
                            slider_id_scan_readout, ]),
                        widgets.HBox([
                            slider_cell_z,
                            slider_cell_z_readout, ]),
                        button_autoscale,
                        floatslider_ylim,
                    ]),
                    interactive_out,
                ]),
            )
    return df_linescan_data


def get_env_change(
        id_sample,
        id_scan_change,
        df_linescan_data,
        # cmap_prev= None,
        # cmap_post= None,
):
    df_assign_id_scan__envChange_sample = analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample,),]
    # display(df_assign_id_scan__envChange_sample)
    # for id_scan_change in id_scan_changes:
    try:
        index = df_assign_id_scan__envChange_sample.index.get_loc(id_scan_change)
    except KeyError as e:
        display(df_assign_id_scan__envChange_sample)
        raise KeyError(f'scan change not found in {df_assign_id_scan__envChange_sample.index}')
    # print(index)
    env_params = df_assign_id_scan__envChange_sample.iloc[index]  # id_scan_change, ]
    id_scan_post_stab = env_params.stab

    # env_params_prev_all = df_assign_id_scan__envChange_sample.loc[:env_params.name, ]
    env_params_prev = None
    id_scan_prev = None
    id_scan_prev_stab = None
    if index > 0:
        env_params_prev = df_assign_id_scan__envChange_sample.iloc[index - 1]
        id_scan_prev_stab = env_params_prev.stab
        id_scan_prev = env_params_prev.name - 1

    id_scan_post = None
    if index < len(df_assign_id_scan__envChange_sample.index) - 1:
        env_params_next = df_assign_id_scan__envChange_sample.iloc[index + 1]
        id_scan_post = env_params_next.name
    # env_params_changes = env_params_prev.compare(env_params)

    # col_changes = env_params_prev.ne(env_params)  # env_params_prev.index[xx.values].tolist()
    # print(col_changes)
    # display(''.join( env_params[col_changes].reset_index().values))

    if env_params_prev is None:
        env_state = [': '.join(val) for val in env_params.loc[lambda df: df.index != 'stab'].sort_index().reset_index().values]
    else:
        env_state = [f'{index}: ' + (f'{row.iloc[0]} -->  {row.iloc[1]}' if row.nunique() > 1 else row.iloc[0]) for
                     index, row in pd.concat([env_params_prev, env_params], axis=1).loc[lambda df: df.index != 'stab'].iterrows()]  # [val for val in ])
    # display(env_params, env_params_prev)
    # display(env_params_changes)
    # print(df_assign_id_scan__envChange_sample.index.get_loc(env_params.name))

    df_linescan_data.loc[(id_sample, slice(id_scan_prev, id_scan_change), slice(None)), 'pre0post1'] = 0
    df_linescan_data.loc[(id_sample, slice(id_scan_change, id_scan_post), slice(None)), 'pre0post1'] = 1

    df_linescan_data.loc[(id_sample, ), 'id_scan_change_stab'] = 0
    if id_scan_prev_stab is not None:
        df_linescan_data.loc[(id_sample, slice(id_scan_prev_stab, id_scan_change), slice(None)), 'id_scan_change_stab'] = 1
    if id_scan_post_stab is not None:
        df_linescan_data.loc[(id_sample, slice(id_scan_post_stab, id_scan_change), slice(None)), 'id_scan_change_stab'] = 1
    """
    if cmap_prev is None:
        cmap_prev= dict(
            cmap_name='Reds',
            cmap_min=0.2,
            cmap_max=1
        )
    if cmap_post is None:
        cmap_post= dict(
            cmap_name='Blues',
            cmap_min=1,
            cmap_max=0.2
        )
    df_linescan_data.loc[(id_sample, id_scan_selector_prev, slice(None)), 'color_change'] = apply_colormap(
        df_index=df_linescan_data.loc[(id_sample, id_scan_selector_prev, slice(None))].index,
        **cmap_prev
    )
    df_linescan_data.loc[(id_sample, id_scan_selector_post, slice(None)), 'color_change'] = apply_colormap(
        df_index=df_linescan_data.loc[(id_sample, id_scan_selector_post, slice(None))].index,
        **cmap_post
    ) 
    """
    # display(df_linescan_data.pre0post1)
    #
    return df_linescan_data, env_state


"""
def apply_colormap(
        df_index,
        cmap_name,
        cmap_min=0,
        cmap_max=1,
):
    color_array = plot.get_colormap(
        cmap_name=cmap_name,
        count_rows=len(df_index),
        cmap_min=cmap_min,
        cmap_max=cmap_max,
    )

    return pd.Series(
        color_array,
        index=df_index,
        dtype="object",
    )
"""


def linescans_change_detail(
        id_sample: str,
        id_scan_change: int,
        self: Optional[pd.DataFrame] = None,
        df_linescans: Optional[pd.DataFrame] = None,
        land_channel_positions: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        discard_default_value: float = np.nan,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,
        # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        dict_norm_default: Optional[dict] = None,  # dict(vmin=0, vmax=2e9),
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        interactive_raw_data=False,
        export_plot=False,
        set_title=True,
        title_add='',
        cmap_prev=None,
        cmap_post=None,
        prev_only_stab=True,
        plot_style=None,
        export_folder='08_linescans',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
        tlim='auto',
        id_scan_legend=False,
        plot_label_x_offset=-0.07,
        plot_label_y_offset=None,
        ax_envs_height=1,
        linescan_ylim=1.2,
        linescan_broken_axes=None,
):
    if linescan_broken_axes is None:
        linescan_broken_axes = []
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if interactive_raw_data:
        if not isinstance(land_channel_positions, list):
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be given')
        if len(land_channel_positions) != 1:
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be of length 1')
    if cmap_prev is None:
        cmap_prev = dict(
            cmap_name='Reds',
            cmap_min=0.2,
            cmap_max=1
        )
    if cmap_post is None:
        cmap_post = dict(
            cmap_name='Blues_r',
            cmap_min=0,
            cmap_max=0.8
        )

    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
            & (df.index.get_level_values('id_sample') == id_sample)
    )].copy()

    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]
    land_channel_positions = df_linescans_selected.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')

    df_linescan_data = self.df_positions.loc[lambda df: (
        (df.index.get_level_values('id_sample') == id_sample)
    )].copy()
    df_linescan_data, env_state = get_env_change(
        id_sample=id_sample,
        id_scan_change=id_scan_change,
        df_linescan_data=df_linescan_data,
    )

    # tlim
    if isinstance(tlim, str):
        if tlim == 'auto':
            tlim = tools.get_lim_with_margin(
                lim=df_linescan_data.loc[lambda df: df.pre0post1.isin([0,1]), 't_abs__min'].agg(['min', 'max']).tolist(),
                margin=0.1,
            )
        else:
            tlim=None
    #print(tlim)
    tchange = df_linescan_data.loc[lambda df: df.pre0post1 == 1].iloc[0].t_abs__min  # roughly from start of scan not from event

    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + list(waxs_name_peaks)  # + ['spacer']
    n_ax___xrf_waxs = len(xrf_waxs_cols)

    n_ax__env = 4  # temp, gas, EC, id_scan
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + [1, ] * n_ax___xrf_waxs
    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = len(land_channel_positions)

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 1, 'top': 0.5, 'right': 1},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 2, 'wspace': 2.5},
            increase_fig_height=1.5,#n_axs / 3.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):

        fig = plt.figure()
        gs = gridspec.GridSpec(
            2, 2,
            width_ratios=[1,2],
            height_ratios=[ax_envs_height, 1-ax_envs_height]
            #n_axs, n_axs_width,
            #height_ratios=axs_height_ratios,
        )
        n_plot_label = 0

        # env_plots
        include_env = ['Gas', 'Temp', 'EC_cur', 'EC_pot', 'spacer']
        axs_env, n_plot_label = gs_plot_envs(
            self=self,
            id_sample=id_sample,
            fig=fig,
            gs=gs[0, 0],
            include_env=include_env,
            n_plot_label=n_plot_label,
            plot_label_only_first=False,
            plot_label_x_offset=plot_label_x_offset,
            plot_label_y_offset=plot_label_y_offset,
            xlims=tlim,
            ax_Gas_legend=ax_Gas_legend,
            x_label_top=False,
        )

        # linescans
        gs_waxs_xrf = gs[:,1].subgridspec(
            nrows=len(xrf_waxs_cols),
            ncols=len(df_linescans_selected.index),
            hspace=0,
            wspace=0,
        )
        ax_waxs_xrf_all = plot.add_empty_subplot(fig, gs_waxs_xrf[:, :])
        ax_waxs_xrf_all.set_ylabel(label_intensity(col=xrf_waxs_cols, dq_dE=True, au=True))
        ax_waxs_xrf_all.set_xlabel(label_z_cell__mm)




        # for land_channel_position in land_channel_positions:
        axs_waxs_xrf = {}
        index_first_lcp = None
        for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
            if n_lcp == 0:
                index_first_lcp = index
            df_linescan_data_selected = df_linescan_data.loc[lambda df: (
                (df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round) ==
                 (
                     row.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round)
                     if isinstance(row.cell_y__mm, float)
                     else np.round(row.cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round)
                 )
                 )
            )].reset_index().set_index(['id_sample', 'cell_y__mm', 'id_scan', 'id_position'])

            if prev_only_stab:
                df_linescan_data_selected_prev = df_linescan_data_selected.loc[lambda df: (
                        (df.pre0post1 == 0)
                        & (df.id_scan_change_stab == 1)
                )].copy()
            else:
                df_linescan_data_selected_prev = df_linescan_data_selected.loc[lambda df: df.pre0post1 == 0].copy()
            df_linescan_data_selected_post = df_linescan_data_selected.loc[lambda df: df.pre0post1 == 1].copy()

            # display(df_linescan_data_selected_prev)
            display(df_linescan_data_selected_post.index.get_level_values('id_scan').unique())

            def get_colormap_norm(
                    vals,
                    cmap_name,
                    cmap_min=0.2,
                    cmap_max=1,
            ):
                if cmap_min >= cmap_max:
                    raise ValueError('cmap_min must be smaller than cmap_max')
                val_span_rel = (vals.max() - vals.min()) / (cmap_max - cmap_min)
                out = {
                    'cmap': cmap_name,
                    'norm': mcolors.Normalize(
                        vmin=vals.min() - val_span_rel * (cmap_min - 0),
                        vmax=vals.max() + val_span_rel * (1 - cmap_max),
                    )
                }
                print(cmap_name, dict(vmin=vals.min() - val_span_rel * (cmap_min - 0),
                        vmax=vals.max() + val_span_rel * (1 - cmap_max),))
                return out

            df_linescan_data_selected_prev.loc[:, 'id_scan_color'] = df_linescan_data_selected_prev.index.get_level_values('id_scan')
            df_linescan_data_selected_post.loc[:, 'id_scan_color'] = df_linescan_data_selected_post.index.get_level_values('id_scan')
            display(df_linescan_data_selected_prev.reset_index().sort_values(by='id_scan').id_scan_color)
            scatter_colors = {
                'prev': get_colormap_norm(
                    df_linescan_data_selected_prev.id_scan_color,   # df_linescan_data_selected_prev.t_abs__min,
                    **cmap_prev
                ),
                'post': get_colormap_norm(
                    df_linescan_data_selected_post.id_scan_color,
                    **cmap_post
                ),
            }

            #if n_lcp == 0:
            ax_id_scan = axs_env[-1]  # 'spacer' # fig.add_subplot(gs[len(axs), :], sharex=axs[0])
            #axs += [ax_id_scan]
            ax_id_scan.scatter(
                't_abs__min',
                #'cell_y__mm', #
                'id_scan_color',  #
                c='id_scan',  #'t_abs__min',
                data=df_linescan_data_selected_prev.reset_index().sort_values(by='id_scan'),
                s=0.5,
                # cmap=cmc.batlow,#'viridis',
                # norm=norm,
                **scatter_colors['prev'],
                label='',
            )
            ax_id_scan.scatter(
                't_abs__min',
                #'cell_y__mm', #
                'id_scan',  #
                c='id_scan_color',  #'t_abs__min',
                data=df_linescan_data_selected_post.reset_index().sort_values(by='id_scan'),
                s=0.5,
                # cmap=cmc.batlow,#'viridis',
                # norm=norm,
                **scatter_colors['post'],
                label='\n'.join(env_state) if id_scan_legend else '',
            )
            ax_id_scan.set_ylabel('id_scan')
            ax_id_scan.legend(fontsize=4, )
            ax_id_scan.set_ylim(tools.get_lim_with_margin(
                lim=[
                    df_linescan_data_selected_prev.index.get_level_values('id_scan').min(),
                    df_linescan_data_selected_post.index.get_level_values('id_scan').max()
                ],
                margin=0.1
            ))
            #ax_id_scan.set_ylim([-1, 0])
            n_plot_label = add_plot_label(
                ax_id_scan, n_plot_label,
                x_offset=plot_label_x_offset,
                y_offset=plot_label_y_offset,
            )

            axs_waxs_xrf[index] = []
            for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
                if xrf_waxs_col not in linescan_broken_axes:
                    ax_linescan = fig.add_subplot(
                        gs_waxs_xrf[len(axs_waxs_xrf[index]), n_lcp], #n_ax__env + 1 + len(axs_waxs_xrf[index])
                        sharex=axs_waxs_xrf[index][0] if len(axs_waxs_xrf[index]) > 0 else None,
                        sharey=axs_waxs_xrf[index_first_lcp][n_col] if len(axs_waxs_xrf[index_first_lcp]) > n_col else None
                    )  # if len(axs) > 0 else None)
                    ax_linescan_zoomed= None
                else:
                    gs_linescan_broken_axes = gs_waxs_xrf[len(axs_waxs_xrf[index]), n_lcp].subgridspec(
                        nrows=2,
                        ncols=1,
                        hspace=0.1,
                    )
                    ax_linescan = fig.add_subplot(
                        gs_linescan_broken_axes[0,0],
                        sharex=axs_waxs_xrf[index][0] if len(axs_waxs_xrf[index]) > 0 else None,
                        sharey=axs_waxs_xrf[index_first_lcp][n_col] if len(
                            axs_waxs_xrf[index_first_lcp]) > n_col else None
                    )
                    ax_linescan_zoomed = fig.add_subplot(
                        gs_linescan_broken_axes[1,0],
                        sharex=ax_linescan,
                        #sharey=axs_waxs_xrf[index_first_lcp][n_col] if len(
                        #    axs_waxs_xrf[index_first_lcp]) > n_col else None
                    )
                    plot.combine_broken_axes(
                        ax_linescan,
                        ax_linescan_zoomed,
                        broken_ratio=1,
                        broken_axis='y',
                        )
                axs_waxs_xrf[index] += [ax_linescan]
                if n_col == 0:
                    ax_linescan.text(
                        0.5, 1.02, row.land_channel.split("_")[0] + r' @ $y_\mathrm{cell}=$ ' + str(index[1]) + ' mm' ,  # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='center',
                        verticalalignment='bottom',
                        transform=ax_linescan.transAxes,
                        fontsize=8,
                    )

                if n_lcp == len(df_linescans_selected.index) - 1:
                    ax_linescan.text(
                        0.95, 0.9, label_element(xrf_waxs_col), #.split('_integrate_')[1],
                        # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='right',
                        verticalalignment='top',
                        transform=ax_linescan.transAxes,
                        fontsize=8,
                    )

                #if n_lcp == 0:
                    # ax.set_ylabel(label_intensity(col=xrf_waxs_col, dq_dE=True, au=True))
                n_plot_label = add_plot_label(
                    ax_linescan, n_plot_label,
                    #x_offset=0.05,
                    #y_offset=-0.01,#plot_label_y_offset,
                    outside_ax=False,
                )

                row_h5_data_columns = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
                xrf_waxs_col_norm = f'{xrf_waxs_col}_norm'
                df_linescan_data_selected_prev.loc[:, xrf_waxs_col_norm] = (
                        (df_linescan_data_selected_prev[xrf_waxs_col] - row_h5_data_columns.cmap_min)
                        / (row_h5_data_columns.cmap_max - row_h5_data_columns.cmap_min)
                )
                df_linescan_data_selected_post.loc[:, xrf_waxs_col_norm] = (
                        (df_linescan_data_selected_post[xrf_waxs_col] - row_h5_data_columns.cmap_min)
                        / (row_h5_data_columns.cmap_max - row_h5_data_columns.cmap_min)
                )
                # Scatter plot on the axis
                for ax in [ax_linescan, ax_linescan_zoomed]:
                    if ax is None:
                        continue
                    ax.yaxis.offsetText.set_position((-0.3, 0))
                    if n_lcp != 0:
                        plt.setp(ax.get_yticklabels(), visible=False)
                        # ax.yaxis.get_offset_text().set_visible(False)
                    # else:
                    #    print(ax.yaxis.get_offset_text())
                    if n_col < len(xrf_waxs_cols) - 1:
                        plt.setp(ax.get_xticklabels(), visible=False)
                    # else:
                    #    ax.set_xlabel(label_z_cell__mm)
                    scatter = ax.scatter(
                        'cell_z__mm',
                        xrf_waxs_col_norm,  #
                        c='id_scan_color',  #'t_abs__min',  # 'tab:blue',#'t_abs__min',
                        data=df_linescan_data_selected_prev.loc[lambda df: ~(df[xrf_waxs_col + '_discard'] == True)],
                        s=0.5,
                        # cmap=cmc.batlow,#'viridis',
                        # norm=norm,
                        **scatter_colors['prev']
                    )
                    scatter = ax.scatter(
                        'cell_z__mm',
                        xrf_waxs_col_norm,  #
                        c='id_scan_color',  #'t_abs__min',  # c='tab:red',#c='t_abs__min',
                        data=df_linescan_data_selected_post.loc[lambda df: ~(df[xrf_waxs_col + '_discard'] == True)],
                        s=0.5,
                        # cmap=cmc.batlow,#'viridis',
                        # norm=norm,
                        **scatter_colors['post']
                    )
                ax_linescan.set_xlim(cell_z_lim[::-1])

                if xrf_waxs_col in linescan_broken_axes:
                    ax_linescan_zoomed.set_ylim([-0.1, linescan_ylim])
                    ax_linescan.set_ylim([linescan_ylim, ax_linescan.get_ylim()[1]])
                else:
                    ax_linescan.set_ylim([-0.1, linescan_ylim])
                #tools.get_lim_with_margin(
                #    lim=[row_h5_data_columns.cmap_min, row_h5_data_columns.cmap_max],
                #    margin=0.1))

        # dashed line of event start -after id_Scan for correct ylim
        for ax in axs_env:
            ylim = ax.get_ylim()
            ax.vlines(
                tchange,
                *ylim,
                'black',
                '--',
            )
            ax.set_ylim(ylim)

        fig.align_ylabels(axs_env)
        fig.align_ylabels([ax_waxs_xrf_all] +[axs[0] for axs in axs_waxs_xrf.values()])
        fig.align_xlabels([ax_waxs_xrf_all, ax_linescan])  # ax is last graph

        export_and_set_title(
            title=f'{id_sample}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_id_scan_change_{id_scan_change}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()

    return df_linescan_data_selected_prev, df_linescan_data_selected_post


def get_df_positions_env_change(
        _df_linescan_data,
        id_sample: Optional[str] = None,

):
    def write_id_scan_interval(id_scan_last_change, id_scan_start, id_scan_stop, env_state, stab):
        #print(f'\t{id_scan_start} --> {id_scan_stop} : {env_state}')
        selector = (_df_linescan_data.index.get_level_values('id_scan') >= id_scan_start)
        if id_scan_stop is not None:
            selector = (selector & (_df_linescan_data.index.get_level_values('id_scan') < id_scan_stop))

        _df_linescan_data.loc[selector, 'id_scan_last_change'] = id_scan_last_change
        _df_linescan_data.loc[selector, 'env_state'] = env_state
        _df_linescan_data.loc[selector, 'id_scan_change_stab'] = stab

    if id_sample is None:
        id_samples = analysis_parameters.df_assign_id_scan__envChange.index.get_level_values('id_sample').unique()
    else:
        id_samples = [id_sample]
    _df_linescan_data = _df_linescan_data.loc[lambda df: (
        (df.index.get_level_values('id_sample').isin(id_samples))
    )].copy()

    for id_sample in id_samples:
        print(id_sample, )

        df_assign_id_scan__envChange_sample = analysis_parameters.df_assign_id_scan__envChange.loc[
                                              (id_sample, slice(None),), :]
        # display(df_assign_id_scan__envChange_sample)
        id_scan_change_nexts = df_assign_id_scan__envChange_sample.index.get_level_values('id_scan_change')[
                               1:].tolist() + [None]
        for ((id_sample, id_scan_change), row), id_scan_change_next in zip(
                df_assign_id_scan__envChange_sample.iterrows(),
                id_scan_change_nexts
        ):
            id_scan_stab = row.stab
            # print(id_sample, id_scan_change, id_scan_stab, id_scan_change_next)
            env_state = '__'.join([''.join(val) for val in row.sort_index().loc[lambda df: df.index != 'stab'].reset_index().values])

            if not np.isnan(id_scan_stab):
                write_id_scan_interval(
                    id_scan_last_change=id_scan_change,
                    id_scan_start=id_scan_change,
                    id_scan_stop=id_scan_stab,
                    env_state=env_state,
                    stab=False,
                )
                write_id_scan_interval(
                    id_scan_last_change=id_scan_change,
                    id_scan_start=id_scan_stab,
                    id_scan_stop=id_scan_change_next,
                    env_state=env_state + '__stab',
                    stab=True,
                )
            else:
                write_id_scan_interval(
                    id_scan_last_change=id_scan_change,
                    id_scan_start=id_scan_change,
                    id_scan_stop=id_scan_change_next,
                    env_state=env_state,
                    stab=False,
                )
    return _df_linescan_data


def linescans_multichanges_detail(
        id_sample: str,
        id_scan_changes: list,
        cmaps: Optional[list] = None,
        cmaps_min: Union[int, list] = 0.2,
        cmaps_max: Union[int, list] = 0.8,
        stabs_only: Union[list, bool] = True,
        self: Optional[pd.DataFrame] = None,
        df_linescans: Optional[pd.DataFrame] = None,
        land_channel_positions: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        discard_default_value: float = np.nan,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,
        # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        dict_norm_default: Optional[dict] = None,  # dict(vmin=0, vmax=2e9),
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        interactive_raw_data=False,
        export_plot=False,
        set_title=True,
        title_add='',
        plot_template_style='singleColumn',
        export_folder='08_linescans',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
):
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if interactive_raw_data:
        if not isinstance(land_channel_positions, list):
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be given')
        if len(land_channel_positions) != 1:
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be of length 1')
    if cmaps is None:
        cmaps = [
             'Blues','Oranges', 'Greens',  'Reds', 'Greys', 'Purples',
            'YlOrBr', 'YlOrRd', 'OrRd', 'PuRd', 'RdPu', 'BuPu',
            'GnBu', 'PuBu', 'YlGnBu', 'PuBuGn', 'BuGn', 'YlGn'][:len(id_scan_changes)]
    if isinstance(cmaps_min, int) or isinstance(cmaps_min, float):
        cmaps_min = [cmaps_min] * len(id_scan_changes)
    if isinstance(cmaps_max, int) or isinstance(cmaps_max, float):
        cmaps_max = [cmaps_max] * len(id_scan_changes)
    if isinstance(stabs_only, bool):
        stabs_only = [stabs_only] * len(id_scan_changes)

    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
            & (df.index.get_level_values('id_sample') == id_sample)
    )].copy()

    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]
    land_channel_positions = df_linescans_selected.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')

    df_linescan_data = self.df_positions.loc[lambda df: (
        (df.index.get_level_values('id_sample') == id_sample)
    )].copy()
    df_linescan_data = join_env_changes(
        _df_linescan_data=df_linescan_data,
        id_sample=id_sample,
    )

    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + list(waxs_name_peaks)  # + ['spacer']
    n_ax___xrf_waxs = len(xrf_waxs_cols)

    n_ax__env = 4  # temp, gas, EC, id_scan
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + [1, ] * n_ax___xrf_waxs
    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = len(land_channel_positions)

    with plt.rc_context(plot.get_style(
            style=plot_template_style,
            add_margins={'left': 0.3, 'top': 0.5, 'right': 1},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 2},
            increase_fig_height=n_axs / 3.5,
            interactive=True,
    )):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            n_axs, n_axs_width,
            # width_ratios=[1, 0.01, 0.1],
            height_ratios=axs_height_ratios,
        )

        axs = []

        # env_plots
        ax_Temp = fig.add_subplot(gs[len(axs), :], sharex=axs[0] if len(axs) > 0 else None)
        axs += [ax_Temp]
        ax_Gas = fig.add_subplot(gs[len(axs), :], sharex=axs[0])
        axs += [ax_Gas]
        ax_ec_pot = fig.add_subplot(gs[len(axs), :], sharex=axs[0])
        axs += [ax_ec_pot]
        ax_ec_cur = ax_ec_pot.twinx()  # fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        # axs+=[ax_ec_cur]
        plot_env_time(
            fig,
            self,
            id_sample,
            ax_Temp,
            ax_Gas,
            ax_ec_pot,
            ax_ec_cur,
            ax_Gas_legend=ax_Gas_legend,
        )

        # adjust t_linescan_lims to selected id_scan_changes
        xlims = ax_Temp.get_xlim()
        times = df_linescan_data.loc[lambda df: (df.index.get_level_values('id_scan') <= id_scan_changes[-1]), 't_abs__min']
        times_margin = (times.iloc[-1] - times.iloc[0])*0.05
        #times.iloc[0]-times_margin
        ax_Temp.set_xlim([xlims[0], times.iloc[-1]+times_margin])


        # id_scans
        ax_id_scan = fig.add_subplot(gs[len(axs), :], sharex=axs[0])
        axs += [ax_id_scan]

        # for land_channel_position in land_channel_positions:
        axs_waxs_xrf = {}
        index_first_lcp = None
        for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
            if n_lcp == 0:
                index_first_lcp = index
            df_linescan_data_selected = df_linescan_data.loc[lambda df: (
                (df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round) ==
                 (
                     row.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round)
                     if isinstance(row.cell_y__mm, float)
                     else np.round(row.cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round)
                 )
                 )
            )].reset_index().set_index(['id_sample', 'cell_y__mm', 'id_scan', 'id_position'])

            axs_waxs_xrf[index] = {}
            for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
                ax = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf[index]), n_lcp],
                    sharey=axs_waxs_xrf[index][xrf_waxs_cols[0]]
                        if xrf_waxs_cols[0] in axs_waxs_xrf[index].keys() else None,
                    sharex=axs_waxs_xrf[index_first_lcp][xrf_waxs_col]
                        if xrf_waxs_col in axs_waxs_xrf[index_first_lcp].keys() else None
                )  # if len(axs) > 0 else None)
                axs_waxs_xrf[index][xrf_waxs_col] = ax
                if n_col == 0:
                    ax.text(
                        0.05, 0.9, row.land_channel,  # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='left',
                        verticalalignment='top',
                        transform=ax.transAxes,
                        fontsize=8,
                    )
                if n_lcp == len(df_linescans_selected.index) - 1:
                    ax.text(
                        0.95, 0.9, xrf_waxs_col.split('_integrate_')[1],
                        # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='right',
                        verticalalignment='top',
                        transform=ax.transAxes,
                        fontsize=8,
                    )
                ax.yaxis.offsetText.set_position((-0.3, 0))
                if n_lcp == 0:
                    ax.set_ylabel(label_z_cell__mm)
                else:
                    plt.setp(ax.get_yticklabels(), visible=False)
                    ax.yaxis.get_offset_text().set_visible(False)
                # else:
                #    print(ax.yaxis.get_offset_text())

                if n_col < len(xrf_waxs_cols) - 1:
                    plt.setp(ax.get_xticklabels(), visible=False)
                else:
                    ax.set_xlabel(label_intensity(au=True))
                ax.xaxis.get_offset_text().set_visible(False)

            for n_scan_change, (id_scan_change, cmap, cmap_min, cmap_max, stab_only) \
                    in enumerate(zip(id_scan_changes, cmaps, cmaps_min, cmaps_max, stabs_only)):
                if stab_only:
                    df_linescan_data_selected_scans = df_linescan_data_selected.loc[lambda df: (
                                (df.id_scan_last_change == id_scan_change)
                                & (df.id_scan_change_stab == True)
                        )]
                else:
                    df_linescan_data_selected_scans = df_linescan_data_selected.loc[lambda df:
                                (df.id_scan_last_change == id_scan_change)
                    ]

                def get_colormap_norm(
                        vals,
                        cmap_name,
                        cmap_min=0.2,
                        cmap_max=1,
                ):
                    if cmap_min >= cmap_max:
                        raise ValueError('cmap_min must be smaller than cmap_max')
                    val_span_rel = (vals.max() - vals.min()) / (cmap_max - cmap_min)
                    return {
                        'cmap': cmap_name,
                        'norm': mcolors.Normalize(
                            vmin=vals.min() - val_span_rel * (cmap_min - 0),
                            vmax=vals.max() + val_span_rel * (1 - cmap_max),
                        )
                    }
                cmap_norm = get_colormap_norm(
                    df_linescan_data_selected_scans.t_abs__min,
                    cmap_name=cmap,
                    cmap_min=cmap_min,
                    cmap_max=cmap_max,
                )

                if n_lcp == 0:
                    ax_id_scan.scatter(
                        't_abs__min',
                        'id_scan',  #
                        c='t_abs__min',
                        data=df_linescan_data_selected_scans.reset_index(),
                        s=0.5,
                        # cmap=cmc.batlow,#'viridis',
                        # norm=norm,
                        **cmap_norm,
                        label=f'{id_scan_change}: {df_linescan_data_selected_scans.env_state.iloc[0]}',
                    )
                    ax_id_scan.set_ylabel('id_scan')
                    ax_id_scan.legend(fontsize=4, )

                for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
                    ax = axs_waxs_xrf[index][xrf_waxs_col]

                    # Scatter plot on the axis
                    scatter = ax.scatter(
                        xrf_waxs_col,  #
                        'cell_z__mm',
                        c='t_abs__min',  # 'tab:blue',#'t_abs__min',
                        data=df_linescan_data_selected_scans.loc[lambda df: ~(df[xrf_waxs_col + '_discard'] == True)],
                        s=0.5,
                        # cmap=cmc.batlow,#'viridis',
                        # norm=norm,
                        **cmap_norm
                    )

                    ax.set_ylim(cell_z_lim)
                    row_h5_data_columns = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
                    extend_xlim = (row_h5_data_columns.cmap_max - row_h5_data_columns.cmap_min) * 0.1
                    ax.set_xlim([row_h5_data_columns.cmap_min - extend_xlim, row_h5_data_columns.cmap_max + extend_xlim])

        export_and_set_title(
            title=f'{id_sample}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_id_scan_changes_{"_".join([str(id_scan_change) for id_scan_change in id_scan_changes])}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg',],
            export_folder=export_folder,
            fig_number=fig_number
        )


        plt.show()
    return df_linescan_data_selected


def linescans_integrated(
        id_sample: str,
        self: Optional[pd.DataFrame]=None,
        df_linescans: Optional[pd.DataFrame]=None,
        land_channel_positions: Optional[list]=None,
        xrf_waxs_name_peaks: Optional[list] = None,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,  # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        cell_z_integrate_lims=None,
        cell_z_integrate_lims_label=None,
        integrate_data_selectors: Optional[list] = None,
        #include_n_intpoints_min=None,
        #include_n_intpoints_max=None,
        integrate_intensity_norm=True,
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        interactive_raw_data=False,
        included_plots: Optional[list] = None,
        export_plot=False,
        set_title=False,
        title_add='',
        plot_style: Optional[dict] = None,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        tlim='auto',
        export_folder='08_linescans',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
        integrate_ylims: Optional[list] = None,
        legend_locs: Optional[list] = None,
        legend_bbox_to_anchors: Optional[list] = None,
        ax_yscales: Optional[list] = None,
):

    if xrf_waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']
        xrf_waxs_name_peaks = xrf_name_peaks + waxs_name_peaks
    #if include_n_intpoints_min is None:
    #    include_n_intpoints_min = [None] * len(xrf_waxs_name_peaks)
    #if include_n_intpoints_max is None:
    #    include_n_intpoints_max = [None] * len(xrf_waxs_name_peaks)
    if integrate_ylims is None:
        integrate_ylims = [None] * len(xrf_waxs_name_peaks)
    if legend_locs is None:
        legend_locs = [None] * len(xrf_waxs_name_peaks)
    if legend_bbox_to_anchors is None:
        legend_bbox_to_anchors = [None] * len(xrf_waxs_name_peaks)
    if ax_yscales is None:
        ax_yscales = ['linear'] * len(xrf_waxs_name_peaks)
    """
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims=cell_z_integrate_lims,
        len_name_peaks=len(xrf_waxs_name_peaks),
        cell_z_integrate_lims_label=cell_z_integrate_lims_label,
        id_sample=id_sample,
    )
    """
    print(cell_z_integrate_lims)
    included_plots_all_sorted = [
            'integrated',
            'max',
            'max_position',
            'count',
            'zrange',
        ]
    if included_plots is None:
        included_plots = included_plots_all_sorted
    else:
        # sort input value
        included_plots = [val for val in included_plots_all_sorted if val in included_plots]

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
            & (df.index.get_level_values('id_sample') == id_sample)
    )].copy()

    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]
    land_channel_positions = df_linescans_selected.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')

    # land_channel_colors
    if len(df_linescans_selected.index) == 2:
        df_linescans_selected.loc[lambda df: df.land_channel.str.contains('land'), 'color'] = color_land
        df_linescans_selected.loc[lambda df: df.land_channel.str.contains('channel'), 'color'] = '#AEC7E8' #(0.6823529411764706, 0.7803921568627451, 0.9098039215686274, 1.0) #'tab:blue' #color_channel
    else:
        land_channel_colors = (
          ['tab:blue', 'tab:orange', 'tab:green', 'tab:red', 'tab:purple',
           'tab:brown', 'tab:pink', 'tab:gray', 'tab:olive','tab:cyan'] * 5)[:len(land_channel_positions)]
        df_linescans_selected.loc[:, 'color'] = land_channel_colors



    # adjust index
    df_linescans_selected = df_linescans_selected.reset_index().set_index(['id_sample', 'land_channel']).sort_index()

    # prepare integrated data
    arr_df_positions_integrated = []
    #cell_z_integrate_lims_label_lcpmod = copy.deepcopy(cell_z_integrate_lims_label)
    cell_z_integrate_lims_label_lcpmod = [] # index n_lcp, n_col
    for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
        print(f'Integrate {index[1]}')
        if cell_z_integrate_lims_label is not None:
            if cell_z_integrate_lims is None:
                # conditions so that cell_z_integrate_lims_label determines cell_z_integrate_lims
                cell_z_integrate_lims_label_lcpmod += [[]]
                for n_lim, cell_z_integrate_lim_label in enumerate(cell_z_integrate_lims_label):
                    lcpmod_lim = f'{cell_z_integrate_lim_label}_{index[1]}'  # index level=1 should be land_channel
                    print('search for', lcpmod_lim)
                    if lcpmod_lim in analysis_parameters.dict_cell_z_integrate_lims[id_sample].keys():
                        cell_z_integrate_lims_label_lcpmod[n_lcp] += [lcpmod_lim]
                        print(f'Adjust lim for land-channel: {cell_z_integrate_lim_label} --> {lcpmod_lim}')
                    else:
                        cell_z_integrate_lims_label_lcpmod[n_lcp] += [cell_z_integrate_lim_label]
        df_temp = self.integrate_along_z(
            id_sample=id_sample,
            id_scans=row.id_scan+analysis_parameters.df_meshes_style.loc[id_sample].index.tolist(),
            cell_y__mm=row.cell_y__mm,
            #waxs_name_peaks=waxs_name_peaks,
            #xrf_name_peaks=xrf_name_peaks,
            xrf_waxs_cols_integrate=xrf_waxs_name_peaks,
            linescans_amesh_cell_y__mm_linking_round=linescans_amesh_cell_y__mm_linking_round,
            cell_z_integrate_lims=cell_z_integrate_lims,
            cell_z_integrate_lims_label=cell_z_integrate_lims_label_lcpmod[n_lcp],
            include_end_reason=['SUCCESS'],
            integrate_data_selectors=integrate_data_selectors,
        )\
        .reset_index().set_index(['id_sample', 'land_channel', 'id_scan'])

        arr_df_positions_integrated += [df_temp]

    #.rename(columns={'t_start_abs__min':'t_abs__min'})\
    df_positions_integrated = pd.concat(arr_df_positions_integrated)\
        .assign(t_abs__min=lambda df: df[['t_start_abs__min', 't_end_abs__min']].mean(axis=1))\
        .sort_index()

    if isinstance(tlim, str):
        if tlim == 'auto':
            tlim = tools.get_lim_with_margin(
                lim=df_positions_integrated.loc[:, 't_abs__min'].agg(['min', 'max']).tolist(),
                margin=0.1,
            )
        else:
            tlim=None

    # plot axes
    # Number ox fig.axes
    #xrf_waxs_name_peaks = xrf_name_peaks + waxs_name_peaks  # + ['spacer']
    n_ax_per_xrf_waxs = len(included_plots) + 1  # 5  # integrate, max, max_position, count, spacer

    axs_height_ratios_per_xrf_waxs = [1 if included_plot != 'count' else .5 for included_plot in included_plots] + [.5]
    # [1, 1, 1, 0.5, 0.5]  # ([1,] * (n_ax_per_xrf_waxs-1) + [.5, ]) * len(xrf_waxs_cols)
    n_ax___xrf_waxs = n_ax_per_xrf_waxs * len(xrf_waxs_name_peaks)

    height_env=1.5
    increase_fig_height = height_env + n_ax___xrf_waxs/3.5

    #n_axs_width = len(land_channel_positions)
    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 1, 'top': 0.5, 'right': 1.5},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 0},
            increase_fig_height=increase_fig_height,  ##n_axs / 3.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            2, 1,
            #n_axs, 1,#n_axs_width,
            # width_ratios=[1, 0.01, 0.1],
            hspace=0.1,
            height_ratios=[height_env, increase_fig_height-height_env], #axs_height_ratios,
        )


        n_plot_label = 0

        # env_plots
        include_env = ['Gas', 'Temp', 'EC_cur', 'EC_pot', 'spacer']
        axs_env, n_plot_label = gs_plot_envs(
            self=self,
            id_sample=id_sample,
            fig=fig,
            gs=gs[0, 0],
            include_env=include_env,
            n_plot_label=n_plot_label,
            plot_label_only_first=False,
            plot_label_x_offset=plot_label_x_offset,
            plot_label_y_offset=plot_label_y_offset,
            xlims=tlim,
            ax_Gas_legend=ax_Gas_legend,
            x_label_top=True,
        )
        ax_id_scan = axs_env[-1]
        ax_id_scan.set_ylabel('id_scan')
        #ax_id_scan.legend(fontsize=4, )
        ax_id_scan.set_ylim(tools.get_lim_with_margin(
            lim=[
                df_positions_integrated.index.get_level_values('id_scan').min(),
                df_positions_integrated.index.get_level_values('id_scan').max()
            ],
            margin=0.1
        ))
        #ax_id_scan.set_ylim([-1, 0])
        n_plot_label = add_plot_label(
            ax_id_scan, n_plot_label,
            x_offset=plot_label_x_offset,
            y_offset=plot_label_y_offset,
        )

        #if t_linescan_lim is not None:
        #    ax_Temp.set_xlim(t_linescan_lim)

        df_linescans_selected.dataset\
            .add_column(
                'label',
                values=(
                    df_linescans_selected.index.get_level_values('land_channel').str.split('_', expand=True).to_frame()[0].values
                    + r' ($y_\mathrm{cell}$ = ' + df_linescans_selected.cell_y_round__mm.astype(str) + ' mm)'
                )
            )\
            .scatter(
                x_col='t_abs__min',
                y_col='id_scan',  #
                data=df_positions_integrated.reset_index().reset_index().set_index(['id_sample', 'land_channel' ,'index']).sort_index(),
                ax=ax_id_scan,
                axlabel_auto=False,
                s=0.5,
            )
        ax_id_scan.legend(markerscale=3)

        # linescans
        gs_waxs_xrf = gs[1,0].subgridspec(
            nrows=len(xrf_waxs_name_peaks),
            ncols=1,
            hspace=0.2,
        )
        axs_waxs_xrf = {included_plot: [] for included_plot in included_plots}

        for n_col, (xrf_waxs_col,  integrate_ylim) in enumerate( #count_min, count_max,
                zip(xrf_waxs_name_peaks,  integrate_ylims)): # include_n_intpoints_min, include_n_intpoints_max,

            gs_waxs_xrf_single = gs_waxs_xrf[n_col, 0].subgridspec(
                nrows=len(included_plots),
                ncols=1,
                hspace=0,
                height_ratios=[]\
                    + ([1] if 'integrated' in included_plots else []) \
                    + ([1] if 'max' in included_plots else []) \
                    + ([1] if 'max_position' in included_plots else []) \
                    + ([0.5] if 'count' in included_plots else []) \
                    + ([0.5] if 'zrange' in included_plots else [])
                )
            # ax_integrated
            n_row = 0
            if 'integrated' in included_plots:
                ax_integrated = fig.add_subplot(
                    gs_waxs_xrf_single[n_row, 0],  #len(axs_waxs_xrf['integrated']) * n_ax_per_xrf_waxs +
                    sharex=axs_env[0],  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['integrated'][n_col] if len(axs_waxs_xrf[index_first_lcp]['integrated']) > n_col else None
                )  # if len(axs) > 0 else None)
                axs_waxs_xrf['integrated'] += [ax_integrated]
                n_row += 1
                ax_integrated.yaxis.offsetText.set_position((-0.2, 0))

                ax_integrated.text(
                    0.02, 0.9, label_element(
                        xrf_waxs_col,
                        at_position=cell_z_integrate_lims_label[n_col] if cell_z_integrate_lims_label is not None else None
                    ),# esrf_data.element_name_from_column( xrf_waxs_col),#.split('_integrate_')[1],
                    # df_linescans_sample.loc[index, 'land_channel'],
                    horizontalalignment='left',
                    verticalalignment='top',
                    transform=ax_integrated.transAxes,
                    fontsize=8,
                    zorder=10,
                )

                ax_integrated.set_ylabel(label_intensity(col=xrf_waxs_col, dq_dE=True, dz=True, au=True, nlines=2))#label_int_intensity_dz_au)
                if integrate_ylim is not None:
                    ax_integrated.set_ylim(integrate_ylim)
                n_plot_label = add_plot_label(
                    ax_integrated, n_plot_label,
                    x_offset=plot_label_x_offset,
                    y_offset=plot_label_y_offset,
                )
                
                #test
                ax_integrated.set_yscale(ax_yscales[n_col])#'log')
                
            # ax_max
            if 'max' in included_plots:
                ax_max = fig.add_subplot(
                    gs_waxs_xrf_single[n_row, 0],
                    sharex=axs_env[0],  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['max'] += [ax_max]
                n_row += 1
                ax_max.yaxis.offsetText.set_position((-0.2, 0))

                ax_max.set_ylabel('max(intensity) / a.u.')

            # ax_max_position
            if 'max_position' in included_plots:
                ax_max_position = fig.add_subplot(
                    gs_waxs_xrf_single[n_row, 0],
                    sharex=axs_env[0],  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['max_position'] += [ax_max_position]
                n_row += 1

                ax_max_position.set_ylabel(label_z_cell_max__mm)

            # ax_count
            if 'count' in included_plots:
                ax_count = fig.add_subplot(
                    gs_waxs_xrf_single[n_row, 0],
                    sharex=axs_env[0],  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['count'] += [ax_count]
                n_row += 1

                ax_count.set_ylabel(r'n$_\mathrm{int. points}$')
                """
                scatter_discarded = ax_integrated_r.scatter(
                    't_abs__min',
                    xrf_waxs_col + '_integrate_z_discarded',  #
                    data=df_scans_integrated,
                    s=0.5,
                    color='tab:orange',
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                )
                """
            if 'zrange' in included_plots:
                ax_zrange = fig.add_subplot(
                    gs_waxs_xrf_single[n_row, 0],
                    sharex=axs_env[0],  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['zrange'] += [ax_zrange]
                n_row += 1

                ax_zrange.set_ylabel(r'$z_\mathrm{cell\ int.\ lims}$')
            # get land-channel specific column names, in case there is land-channel specific integration
            xrf_waxs_cols_integrate_z_renamed = []
            for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
                xrf_waxs_col_integrate_z_rename = xrf_waxs_col
                if cell_z_integrate_lims_label_lcpmod is not None:
                    #if cell_z_integrate_lims_label[n_col] in cell_z_integrate_lims_label_lcpmod.keys():
                    xrf_waxs_col_integrate_z_rename = f'{xrf_waxs_col}_{cell_z_integrate_lims_label_lcpmod[n_lcp][n_col]}'
                xrf_waxs_cols_integrate_z_renamed += [xrf_waxs_col_integrate_z_rename]

            # normalization: max-value same for land and channel
            xrf_waxs_col_integrate_max = df_positions_integrated[
                [col+ '_integrate_z' for col in xrf_waxs_cols_integrate_z_renamed]
            ].max(axis=None) # axis=None ensures max over all axis

            for n_lcp, xrf_waxs_col_integrate_z_rename in enumerate(xrf_waxs_cols_integrate_z_renamed):

                df_linescans_selected_lcp = df_linescans_selected.iloc[[n_lcp]].copy()
                df_positions_integrated_selected = df_positions_integrated.copy()
                #if count_min is not None:
                #    df_positions_integrated_selected = df_positions_integrated_selected.loc[lambda df: df[xrf_waxs_col_integrate_z_rename + '_count'] >= count_min]
                #if count_max is not None:
                #    df_positions_integrated_selected = df_positions_integrated_selected.loc[lambda df: df[xrf_waxs_col_integrate_z_rename + '_count'] <= count_max]
                if 'integrated' in included_plots:
                    xrf_waxs_col_integrate = xrf_waxs_col_integrate_z_rename + '_integrate_z'
                    if integrate_intensity_norm:
                        xrf_waxs_col_integrate_norm = xrf_waxs_col_integrate_z_rename + '_norm'

                        df_positions_integrated_selected.loc[:, xrf_waxs_col_integrate_norm] = (
                                df_positions_integrated_selected[xrf_waxs_col_integrate]
                                #/ df_positions_integrated_selected[xrf_waxs_col_integrate].max() # not land_channel specific normalization
                                / xrf_waxs_col_integrate_max
                        )

                    #cell_z_int_lims_label = max([cell_z_integrate_lims_label[n_col], cell_z_integrate_lims_label_lcpmod[n_lcp][n_col]], key=len) # choose longest label

                    df_linescans_selected_lcp.dataset.scatter(
                        x_col='t_abs__min',
                        y_col=xrf_waxs_col_integrate_norm if integrate_intensity_norm else xrf_waxs_col_integrate_z_rename,
                        # xrf_waxs_col + '_integrate_z',  #
                        data=df_positions_integrated_selected,
                        ax=ax_integrated,
                        axlabel_auto=False,
                        label=f'{df_linescans_selected_lcp.index.get_level_values("land_channel")[0].split("_")[0]}' #.to_frame()[0].values}'
                              + (r': $z_\mathrm{cell, int. limits}=$ '
                                 +f"({', '.join([str(val) for val in np.array(analysis_parameters.dict_cell_z_integrate_lims[id_sample][cell_z_integrate_lims_label_lcpmod[n_lcp][n_col]]).round(2)])})"
                                 +' mm'
                                 if cell_z_integrate_lims_label is not None else ''
                                 ),
                        s=0.5,
                    )
                if 'max' in included_plots:
                    df_linescans_selected_lcp.dataset.scatter(
                        ax=ax_max,
                        x_col='t_abs__min',
                        y_col=xrf_waxs_col_integrate_z_rename + '_max',  #
                        data=df_positions_integrated_selected,
                        axlabel_auto=False,
                        s=0.5,
                    )

                if 'max_position' in included_plots:
                    df_linescans_selected_lcp.dataset.scatter(
                        ax=ax_max_position,
                        x_col='t_abs__min',
                        y_col='cell_z__mm_at_' + xrf_waxs_col_integrate_z_rename + '_max',  #
                        data=df_positions_integrated_selected,
                        axlabel_auto=False,
                        # color='tab:orange',
                        s=0.5,
                    )
                    if cell_z_lim is None:
                        cell_z_lims = [df_positions_integrated_selected.cell_z_integrate_min__mm.min(),
                                       df_positions_integrated_selected.cell_z_integrate_max__mm.max()]
                        cell_z_lims_sum = cell_z_lims[1] - cell_z_lims[0]
                        ax_max_position.set_ylim(cell_z_lims[0] - cell_z_lims_sum * 0.1,
                                                 cell_z_lims[1] + cell_z_lims_sum * 0.1)
                    else:
                        ax_max_position.set_ylim(cell_z_lim)
                if 'count' in included_plots:
                    df_linescans_selected_lcp.dataset.scatter(
                        ax=ax_count,
                        x_col='t_abs__min',
                        y_col=xrf_waxs_col_integrate_z_rename + '_count',  #
                        data=df_positions_integrated_selected,
                        axlabel_auto=False,
                        s=0.5,
                        # color='tab:orange',
                    )
                if 'zrange' in included_plots:
                    df_linescans_selected_lcp.dataset.scatter(
                        ax=ax_zrange,
                        x_col='t_abs__min',
                        y_col=xrf_waxs_col_integrate_z_rename + '_zlim_min',  #
                        data=df_positions_integrated_selected,
                        axlabel_auto=False,
                        s=0.5,
                        # color='tab:orange',
                    ).scatter(
                        ax=ax_zrange,
                        x_col='t_abs__min',
                        y_col=xrf_waxs_col_integrate_z_rename + '_zlim_max',  #
                        data=df_positions_integrated_selected,
                        axlabel_auto=False,
                        s=0.5,
                        # color='tab:orange',
                    )
            if 'integrated' in included_plots:
                ax_integrated.legend(
                    loc=legend_locs[n_col],
                    bbox_to_anchor=legend_bbox_to_anchors[n_col],
                    markerscale=3
                )
        for n, included_plot in enumerate(included_plots):
            if n < len(included_plots) - 1:
                # all blocks not last plot
                for ax in axs_waxs_xrf[included_plot]:
                    plt.setp(ax.get_xticklabels(), visible=False)
            else:  # last plot per block
                # last plot in last block set xlabel
                axs_waxs_xrf[included_plot][-1].set_xlabel('$t$ / min')

        id_scan_maps = analysis_parameters.df_meshes_style.loc[id_sample].index.values
        #[id_scan for id_scan in df_positions_integrated.index.get_level_values('id_scan') if
        #id_scan in analysis_parameters.df_meshes_style.loc[id_sample].index.values]
        #print(id_scan_maps)
        if len(id_scan_maps)>0:
            plot_meshes_selected_time(
                self.df_scans.loc[lambda df: (
                    (df.index.get_level_values('id_sample')==id_sample)
                    &(df.index.get_level_values('id_scan').isin(id_scan_maps))
                )].copy(), #[(id_sample, id_scan_map)],],
                ax=axs_env[-1],  # ax_id_scan,
                axs_inside=axs_env,
                position='below',
            )
            plot_meshes_selected_time(
                self.df_scans.loc[lambda df: (
                    (df.index.get_level_values('id_sample')==id_sample)
                    &(df.index.get_level_values('id_scan').isin(id_scan_maps))
                )].copy(), #[(id_sample, id_scan_map)],],
                ax=sum(list(axs_waxs_xrf.values()), [])[0],  # ax_id_scan,
                axs_inside=sum(list(axs_waxs_xrf.values()), []),
                position='above',
            )
        fig.align_ylabels(sum(list(axs_waxs_xrf.values()), []))

        export_and_set_title(
            title=f'integrated_{id_sample}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()

    return df_linescans_selected, df_positions_integrated


def linescans_integrated_old(
        id_sample: str,
        self: Optional[pd.DataFrame]=None,
        df_linescans: Optional[pd.DataFrame]=None,
        land_channel_positions: Optional[list]=None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        exclude_discarded_value: bool = True,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,  # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        dict_norm_default: Optional[dict] = None, #dict(vmin=0, vmax=2e9),
        cell_z_integrate_lims=None,
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        spacer_between_land_channel=False,
        interactive_raw_data=False,
        export_plot=False,
        set_title=True,
        title_add='',
        xlims=None,
        plot_template_style='singleColumn',
        ax_Gas_legend: Optional[dict] = None,
):
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
            & (df.index.get_level_values('id_sample') == id_sample)
    )].copy()

    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]
    land_channel_positions = df_linescans_selected.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')

    # plot axes
    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + waxs_name_peaks  # + ['spacer']
    n_ax___xrf_waxs = len(xrf_waxs_cols) * 3  # integrate, max/count, spacer

    n_ax__env = 4  # temp, gas, EC, id_scan
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + [1, 1, 0.5, ] * len(xrf_waxs_cols)
    #print(n_axs, len(axs_height_ratios))
    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = len(land_channel_positions)

    with plt.rc_context(plot.get_style(
            style=plot_template_style,
            add_margins={'left': 1, 'top': 0.5, 'right': 1.5},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 0},
            increase_fig_height=n_axs / 3.5,
            interactive=True,
    )):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            n_axs, n_axs_width,
            # width_ratios=[1, 0.01, 0.1],
            height_ratios=axs_height_ratios,
        )

        axs = []

        # env_plots
        ax_Temp = fig.add_subplot(gs[len(axs), 0], sharex=axs[0] if len(axs) > 0 else None)
        axs += [ax_Temp]
        ax_Gas = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_Gas]
        ax_ec_pot = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_ec_pot]
        ax_ec_cur = ax_ec_pot.twinx()  # fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        # axs+=[ax_ec_cur]
        plot_env_time(
            fig,
            self,
            id_sample,
            ax_Temp,
            ax_Gas,
            ax_ec_pot,
            ax_ec_cur,
            ax_Gas_legend=ax_Gas_legend,
        )
        ax_id_scan = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_id_scan]

        # linescans
        axs_waxs_xrf = {}
        index_first_lcp = None
        for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
            id_sample, cell_y_round__mm = index
            if n_lcp == 0:
                index_first_lcp = index
            df_scans_integrated = self.integrate_along_z(
                id_sample=id_sample,
                id_scans=row.id_scan,
                cell_y__mm=row.cell_y__mm,
                waxs_name_peaks=waxs_name_peaks,
                xrf_name_peaks=xrf_name_peaks,
                linescans_amesh_cell_y__mm_linking_round=linescans_amesh_cell_y__mm_linking_round,
                cell_z_integrate_lims=cell_z_integrate_lims,
            )

            ax_id_scan.scatter(
                df_scans_integrated.t_abs__min.values,
                df_scans_integrated.index.get_level_values('id_scan').values,
                #color='tab:blue',
                s=0.5,
                label=f'{row.land_channel}',
            )

            axs_waxs_xrf[index] = {
                'integrated': [],
                'max': [],
                'integrated_r': [],
                'max_r': [],
            }
            for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
                ax_integrated = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf[index]['integrated'])*3, n_lcp],
                    sharex=ax_Temp,  # axs_waxs_xrf[index]['integrated'][0] if len(axs_waxs_xrf[index]['integrated']) > 0 else None,
                    sharey=axs_waxs_xrf[index_first_lcp]['integrated'][n_col] if len(axs_waxs_xrf[index_first_lcp]['integrated']) > n_col else None
                )  # if len(axs) > 0 else None)
                axs_waxs_xrf[index]['integrated'] += [ax_integrated]

                ax_integrated_r = ax_integrated.twinx()
                if len(axs_waxs_xrf[index_first_lcp]['integrated_r']) > n_col:
                    ax_integrated_r.sharey(axs_waxs_xrf[index_first_lcp]['integrated_r'][n_col])
                axs_waxs_xrf[index]['integrated_r'] += [ax_integrated_r]


                ax_max = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf[index]['max'])*3 + 1, n_lcp],
                    sharex=ax_integrated,
                    sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf[index]['max'] += [ax_max]

                ax_max_r = ax_max.twinx()
                if len(axs_waxs_xrf[index_first_lcp]['max_r']) > n_col:
                    ax_max_r.sharey(axs_waxs_xrf[index_first_lcp]['max_r'][n_col])
                axs_waxs_xrf[index]['max_r'] += [ax_max_r]

                if n_col == 0:
                    ax_integrated.text(
                        0.05, 0.9, row.land_channel,  # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='left',
                        verticalalignment='top',
                        transform=ax_integrated.transAxes,
                        fontsize=8,
                        zorder=10,
                    )
                if n_lcp == 0:
                    ax_integrated.set_ylabel('linescan\nintegrated')
                    ax_max.set_ylabel('linescan\nymax')
                if n_lcp == len(df_linescans_selected.index) - 1:
                    ax_integrated.text(
                        0.95, 0.9, xrf_waxs_col.split('_integrate_')[1],
                        # df_linescans_sample.loc[index, 'land_channel'],
                        horizontalalignment='right',
                        verticalalignment='top',
                        transform=ax_integrated.transAxes,
                        fontsize=8,
                        zorder=10,
                    )
                    ax_integrated_r.set_ylabel('n integrated,\nn discarded')
                    ax_max_r.set_ylabel('cell_z at ymax')
                for ax in [ax_integrated, ax_max, ]:
                    ax.yaxis.offsetText.set_position((-0.3, 0))
                    if n_lcp != 0:
                        plt.setp(ax.get_yticklabels(), visible=False)
                        ax.yaxis.get_offset_text().set_visible(False)
                for ax in [ax_integrated_r, ax_max_r, ]:
                    if n_lcp != len(df_linescans_selected.index) - 1:
                        plt.setp(ax.get_yticklabels(), visible=False)
                        ax.yaxis.get_offset_text().set_visible(False)
                # else:
                #    print(ax.yaxis.get_offset_text())

                plt.setp(ax_integrated.get_xticklabels(), visible=False)
                #if n_col < len(xrf_waxs_cols) - 1:
                #    plt.setp(ax_max.get_xticklabels(), visible=False)


                scatter_counts = ax_integrated_r.scatter(
                    't_abs__min',
                    xrf_waxs_col + '_count',  #
                    data=df_scans_integrated,
                    s=0.5,
                    color='tab:green',
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                )
                scatter_discarded = ax_integrated_r.scatter(
                    't_abs__min',
                    xrf_waxs_col + '_integrate_z_discarded',  #
                    data=df_scans_integrated,
                    s=0.5,
                    color='tab:orange',
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                )
                scatter_integrate = ax_integrated.scatter(
                    't_abs__min',
                    xrf_waxs_col + '_integrate_z',  #
                    data=df_scans_integrated,
                    s=0.5,
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                    # zindex=10
                )
                scatter_max_cell_z = ax_max_r.scatter(
                    't_abs__min',
                    'cell_z__mm_at_' + xrf_waxs_col + '_max',  #
                    data=df_scans_integrated,
                    s=0.5,
                    color='tab:orange',
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                )
                scatter_max = ax_max.scatter(
                    't_abs__min',
                    xrf_waxs_col + '_max',  #
                    data=df_scans_integrated,
                    s=0.5,
                    # cmap=cmc.batlow,#'viridis',
                    # norm=norm,
                )
                ax_max_r.set_ylim(cell_z_lim)
            for plot_type in axs_waxs_xrf[index].keys():
                fig.align_ylabels(axs_waxs_xrf[index][plot_type])

        ax_id_scan.legend()

        export_and_set_title(
            title=f'integrated_{id_sample}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder='08_linescans',
        )
        plt.show()

    return df_scans_integrated


def prepare_data_meshes_integrated(
        self: [pd.DataFrame],
        id_sample: str,
        id_scans: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        xrf_waxs_cols_integrate: Optional[list] = None,
        update_dict_norm_excel: bool = False,
        cell_z_integrate_lims: Optional[list] = None,
        integrate_data_selectors: Optional[list] = None,
):
    """

    Args:
        self:
        id_sample:
        id_scans:
        xrf_name_peaks:
        waxs_name_peaks:
        xrf_waxs_cols_integrate:
        update_dict_norm_excel:
        cell_z_integrate_lims:
        integrate_data_selectors:

    Returns:

    """
    """ no need will do this later
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims,
        len_name_peaks=len(xrf_name_peaks)+len(waxs_name_peaks),
    )
    """
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if id_scans is None:
        df_meshes_selected = self.df_scans.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.title.str.startswith('amesh'))
                & (df.end_reason == 'SUCCESS')
        )].copy()
    else:
        df_meshes_selected = self.df_scans.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
                & (df.title.str.startswith('amesh'))
        )].copy()

    # exclude some meshes
    if any([ index in df_meshes_selected.index for index in analysis_parameters.exclude_meshes]):
        df_meshes_selected = df_meshes_selected.loc[
            lambda df: ~df.index.isin(df_meshes_selected.loc[analysis_parameters.exclude_meshes, :].index)
        ]


    # integrated data
    arr_integrations = self.df_positions.loc[lambda df: (
            (df.index.get_level_values('id_sample') == id_sample)
            & (df.index.get_level_values('id_scan').isin(df_meshes_selected.index.get_level_values('id_scan')))
    ), :].reset_index().loc[:, ['id_sample', 'id_scan', 'cell_y_round__mm', ]].drop_duplicates().values
    # display(arr_integrations)
    print('Begin integration')
    arr_df_positions_integrated = []
    for (id_sample_selected, id_scan, cell_y_round__mm) in arr_integrations:
        df_temp = self.integrate_along_z(
            id_sample=id_sample_selected,
            id_scans=id_scan,
            cell_y__mm=cell_y_round__mm,
            waxs_name_peaks=waxs_name_peaks,
            xrf_name_peaks=xrf_name_peaks,
            xrf_waxs_cols_integrate=xrf_waxs_cols_integrate,
            linescans_amesh_cell_y__mm_linking_round=2,
            cell_z_integrate_lims=cell_z_integrate_lims,
            integrate_data_selectors=integrate_data_selectors,
        )
        # df_temp.loc[:, 'id_position_y'] = id_position_y

        arr_df_positions_integrated += [df_temp]
        # break
    print('Finished integration')
    df_positions_integrated = pd.concat(arr_df_positions_integrated).set_index('id_position_y', append=True)

    return (
        df_meshes_selected, df_positions_integrated,
        #xrf_name_peaks, waxs_name_peaks, # slower but possible to raise error on title_add
    )


def plot_meshes_selected_time(
        df_meshes_selected,
        ax,
        position: str = 'inside',
        axs_inside: Optional[list] = None,
        **kwargs,
):
    # df with start and end timestamp for fill_between in ax_id_scan
    start = df_meshes_selected[['t_start__timestamp']].rename(columns={'t_start__timestamp': 't__timestamp'})
    start.loc[:, 'id_scan_time'] = 0

    end = df_meshes_selected[['t_end__timestamp']].rename(columns={'t_end__timestamp': 't__timestamp'})
    end.loc[:, 'id_scan_time'] = 1

    df_meshes_selected_time_data = pd.concat([start, end]).set_index('id_scan_time', append=True).sort_index()
    df_meshes_selected_time_data.loc[:, 't_abs__min'] = esrf_data.timesync(df_meshes_selected_time_data, time_col='t__timestamp')

    df_meshes_selected.loc[:, 'color'] = analysis_parameters.df_meshes_style.color

    return_list=[]
    if position == 'inside':
        ylim = ax.get_ylim()
        df_meshes_selected.dataset.fill_between(
            x_col='t_abs__min',
            y_col=ylim[0],  #
            y2_col=ylim[1],  #
            data=df_meshes_selected_time_data,
            ax=ax,
            axlabel_auto=False,
            #alpha=0.5,  # if change this also change esrf_data.plot_mesh_maps_label_text with time_bar_top
            **kwargs
        )
        ax.set_ylim(ylim)
    elif position in['below', 'above']:
        height = tools.get_ax_text_height(plt.gcf(), ax, fontsize=6,)*1.5#0.08
        #print(height)
        for (id_sample, id_scan), row in df_meshes_selected.iterrows():
            mesh_style = analysis_parameters.df_meshes_style.loc[(id_sample, id_scan)]
            x0, y0, width, height = (
                df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][0],  # 0,
                (-0.02 - height if position == 'below' else 1.02),
                df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][1]
                    - df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][0],
                height
            )
            rect = patches.Rectangle(
                (x0, y0), width, height,
                #xy=(
                #    df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][0] , #0,
                #    -0.03-height
                #),
                #width=df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][1]
                #      -df_meshes_selected_time_data.loc[(id_sample, id_scan), 't_abs__min'][0],
                #height=height,
                transform=transforms.blended_transform_factory(ax.transData, ax.transAxes),
                # color='gray',
                fc=mesh_style.color,  # (0.4,0.4,0.4,0.2),
                #ec='black',#'(0.8, 0.8, 0.8,),
                #linewidth=0,
                #alpha=0.3,
                # zorder=0
                #linestyle='--',
                clip_on=False
            )
            return_list += [rect]
            ax.add_patch(rect)
            ax.text(
                x0+width/2,
                y0+height/2,
                mesh_style.id_map_roman, #+ ': 100 mL min$^{-1}$, 0 A cm$^{-2}$, 60°C',
                transform=transforms.blended_transform_factory(ax.transData, ax.transAxes),
                fontsize=7,
                ha='center',
                va='center',
            )

        if axs_inside is not None:
            add_label = True
            for ax in axs_inside:
                ylim = ax.get_ylim()
                df_meshes_selected.dataset\
                    .add_column('label', values=['map recorded' if add_label else ''], rowindexer_first_of_group='id_sample')\
                    .fill_between(
                        x_col='t_abs__min',
                        y_col=ylim[0],  #
                        y2_col=ylim[1],  #
                        data=df_meshes_selected_time_data,
                        ax=ax,
                        axlabel_auto=False,
                        color='grey',
                        alpha=0.3,
                        linewidth=0,
                        #label='map recorded'
                        # alpha=0.5,  # if change this also change esrf_data.plot_mesh_maps_label_text with time_bar_top
                        **kwargs
                    )
                add_label=False
                ax.set_ylim(ylim)
    return return_list


def meshes_integrated(**kwargs):
    warnings.warn('use meshes_integrated_z')
    return meshes_integrated_z(**kwargs)


def meshes_integrated_z(
        self: [pd.DataFrame],
        id_sample: str,
        prepare_data_meshes_integrated_return: Optional[list] = None,
        id_scans: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        cell_z_integrate_lims=None,
        cell_z_integrate_lims_label=None,
        integrate_data_selectors: Optional[list] = None,
        update_dict_norm_excel=False,
        interactive_raw_data=False,
        set_title=True,
        export_plot=False,
        plot_template_style='singleColumn',
        included_plots: Optional[list] = None,
        title_add='',
        map_colors=None,
        export_folder='08_mesh_maps',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
):
    if title_add == '' and export_plot:
        if waxs_name_peaks is not None or xrf_name_peaks is not None or included_plots is not None:
            raise ValueError('Give a title for specified plots')
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims=cell_z_integrate_lims,
        len_name_peaks=len(xrf_name_peaks)+len(waxs_name_peaks),
        cell_z_integrate_lims_label=cell_z_integrate_lims_label,
        id_sample=id_sample,
    )
    included_plots_all_sorted = [
            'integrated',
            'max',
            'max_position',
            'count',
        ]
    if included_plots is None:
        included_plots = included_plots_all_sorted
    else:
        # sort input value
        included_plots = [val for val in included_plots_all_sorted if val in included_plots]

    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    if prepare_data_meshes_integrated_return is None:
        prepare_data_meshes_integrated_return \
            = prepare_data_meshes_integrated(
                self=self,
                id_sample=id_sample,
                id_scans=id_scans,
                xrf_name_peaks=xrf_name_peaks,
                waxs_name_peaks=waxs_name_peaks,
                update_dict_norm_excel=update_dict_norm_excel,
                cell_z_integrate_lims=cell_z_integrate_lims,
                integrate_data_selectors=integrate_data_selectors,
        )

    (
        df_meshes_selected, df_positions_integrated,
        #xrf_name_peaks, waxs_name_peaks,
    ) = prepare_data_meshes_integrated_return



    # color
    if map_colors is None:
        #map_colors = 'tab20'
        df_meshes_selected.loc[:, 'color'] = analysis_parameters.df_meshes_style.color  # pre-defined map colors
    else:
        raise Exception('Use default color for maps!')
        """
        if isinstance(map_colors, str):
            df_meshes_selected = df_meshes_selected.dataset.add_column('color', values=map_colors, ).return_dataset()
        else:
            df_meshes_selected.loc[:, 'color'] = map_colors[:len(df_meshes_selected.index)]
        """

    if integrate_data_selectors is None:
        integrate_data_selectors = ['all']
    linestyles = ['-', '--', ':', '-.'][:len(integrate_data_selectors)]
    integrate_data_selectors_styles = {col: {'linestyle':value} for col, value in zip(integrate_data_selectors, linestyles)}



    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + waxs_name_peaks  # + ['spacer']
    n_ax_per_xrf_waxs = len(included_plots) + 1  # 5  # integrate, max, max_position, count, spacer

    axs_height_ratios_per_xrf_waxs = [1 if included_plot != 'count' else .5 for included_plot in included_plots] + [.5]
    # [1, 1, 1, 0.5, 0.5]  # ([1,] * (n_ax_per_xrf_waxs-1) + [.5, ]) * len(xrf_waxs_cols)
    n_ax___xrf_waxs = n_ax_per_xrf_waxs * len(xrf_waxs_cols)

    n_ax__env = 3  # temp, gas, EC
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + axs_height_ratios_per_xrf_waxs * len(xrf_waxs_cols)
    # print(n_axs, len(axs_height_ratios))

    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = 1

    with plt.rc_context(plot.get_style(
            style=plot_template_style,
            add_margins={'left': 1, 'top': 0.5, 'right': 1.5},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 0},
            increase_fig_height=n_axs / 3.5,
            interactive=True,
    )):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            n_axs, n_axs_width,
            # width_ratios=[1, 0.01, 0.1],
            height_ratios=axs_height_ratios,
        )

        axs = []

        # env_plots
        ax_Temp = fig.add_subplot(gs[len(axs), 0], sharex=axs[0] if len(axs) > 0 else None)
        axs += [ax_Temp]
        ax_Gas = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_Gas]
        ax_ec_pot = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_ec_pot]
        ax_ec_cur = ax_ec_pot.twinx()  # fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        # axs+=[ax_ec_cur]
        plot_env_time(
            fig,
            self,
            id_sample,
            ax_Temp,
            ax_Gas,
            ax_ec_pot,
            ax_ec_cur,
            ax_Gas_legend=ax_Gas_legend,
        )
        #ax_id_scan = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        #axs += [ax_id_scan]

        plot_meshes_selected_time(
            df_meshes_selected,
            ax=ax_ec_pot,
            axs_inside=[ax_Temp,
            ax_Gas,
            ax_ec_pot,],
            position='below',
        )

        # linescans
        axs_waxs_xrf = {}
        index_first_lcp = None
        # for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
        #    id_sample, cell_y_round__mm = index
        #    df_scans_integrated

        """
        ax_id_scan.plot(
            df_scans_integrated.t_abs__min.values,
            df_scans_integrated.index.get_level_values('id_scan').values,
            #color='tab:blue',
            s=0.5,
            label=f'{row.land_channel}',
        )
        """

        def plot_loop_integrate_data_selectors(
                df,
                y_col_base,
                y_col_integrate_col,
                **kwargs
        ):
            for integrate_data_selector, style in integrate_data_selectors_styles.items():
                if integrate_data_selector != 'all':
                    y_col = y_col_base + '_' + integrate_data_selector + y_col_integrate_col
                else:
                    y_col = y_col_base + y_col_integrate_col
                df.dataset.plot(
                    y_col=y_col,
                    linestyle=style['linestyle'],
                    label=integrate_data_selector,
                    **kwargs,
                )

        axs_waxs_xrf = {included_plot: [] for included_plot in included_plots}

        for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
            # ax_integrated
            n_row = 0
            if 'integrated' in included_plots:
                ax_integrated = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf['integrated']) * n_ax_per_xrf_waxs + n_row, 0],
                    sharex=axs_waxs_xrf['integrated'][0] if len(axs_waxs_xrf['integrated']) > 0 else None,  # ax_Temp,  #
                    # sharey=axs_waxs_xrf[index_first_lcp]['integrated'][n_col] if len(axs_waxs_xrf[index_first_lcp]['integrated']) > n_col else None
                )  # if len(axs) > 0 else None)
                axs_waxs_xrf['integrated'] += [ax_integrated]
                n_row += 1
                ax_integrated.yaxis.offsetText.set_position((-0.2, 0))

                ax_integrated.text(
                    0.05, 0.9, label_element(xrf_waxs_col),  # esrf_data.element_name_from_column(xrf_waxs_col), #.split('_integrate_')[1],
                    # df_linescans_sample.loc[index, 'land_channel'],
                    horizontalalignment='left',
                    verticalalignment='top',
                    transform=ax_integrated.transAxes,
                    fontsize=8,
                    zorder=10,
                )

                # df_meshes_selected.dataset.plot(
                plot_loop_integrate_data_selectors(
                    df=df_meshes_selected,
                    x_col='cell_y__mm',
                    y_col_base=xrf_waxs_col,
                    y_col_integrate_col='_integrate_z',
                    #y_col=xrf_waxs_col + '_integrate_z',  #
                    data=df_positions_integrated,
                    ax=ax_integrated,
                    axlabel_auto=False,
                )
                ax_integrated.set_ylabel(label_intensity(col=xrf_waxs_col, dq_dE=True, dz=True, au=True))  # label_int_intensity_dz_au)

            # ax_max
            if 'max' in included_plots:
                ax_max = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf['max']) * n_ax_per_xrf_waxs + n_row, 0],
                    sharex=ax_integrated,
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['max'] += [ax_max]
                n_row += 1
                ax_max.yaxis.offsetText.set_position((-0.2, 0))
                plot_loop_integrate_data_selectors(
                    df=df_meshes_selected,
                    x_col='cell_y__mm',
                    y_col_base=xrf_waxs_col,
                    y_col_integrate_col='_max',  #
                    ax=ax_max,
                    data=df_positions_integrated,
                    axlabel_auto=False,
                )

                ax_max.set_ylabel('Maximum along z')

            # ax_max_position
            if 'max_position' in included_plots:
                ax_max_position = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf['max_position']) * n_ax_per_xrf_waxs + n_row, 0],
                    sharex=ax_integrated,
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['max_position'] += [ax_max_position]
                n_row += 1

                plot_loop_integrate_data_selectors(
                    df=df_meshes_selected,
                    x_col='cell_y__mm',
                    y_col_base='cell_z__mm_at_' + xrf_waxs_col,
                    y_col_integrate_col='_max',  #ax=ax_max_position,
                    data=df_positions_integrated,
                    axlabel_auto=False,
                    # color='tab:orange',
                )
                cell_z_lims = [df_positions_integrated.cell_z_integrate_min__mm.min(),
                               df_positions_integrated.cell_z_integrate_max__mm.max()]
                cell_z_lims_sum = cell_z_lims[1] - cell_z_lims[0]
                ax_max_position.set_ylim(cell_z_lims[0] - cell_z_lims_sum * 0.1, cell_z_lims[1] + cell_z_lims_sum * 0.1)
                ax_max_position.set_ylabel(label_z_cell_max__mm)

            # ax_count
            if 'count' in included_plots:
                ax_count = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf['count']) * n_ax_per_xrf_waxs + n_row, 0],
                    sharex=ax_integrated,
                    # sharey=axs_waxs_xrf[index_first_lcp]['max'][n_col] if len(axs_waxs_xrf[index_first_lcp]['max']) > n_col else None
                )
                axs_waxs_xrf['count'] += [ax_count]
                n_row += 1

                plot_loop_integrate_data_selectors(
                    df=df_meshes_selected,
                    x_col='cell_y__mm',
                    y_col_base=xrf_waxs_col,
                    y_col_integrate_col='_count',  #
                    ax=ax_count,
                    data=df_positions_integrated,
                    axlabel_auto=False,
                    # color='tab:orange',
                )

                ax_count.set_ylabel(r'n$_\mathrm{integrated points}$')
            else:
                for integrate_data_selector, style in integrate_data_selectors_styles.items():
                    if integrate_data_selector != 'all':
                        y_col = xrf_waxs_col + '_' + integrate_data_selector + '_count'
                    else:
                        y_col = xrf_waxs_col + '_count'
                    unique_counts = df_positions_integrated[y_col].unique()
                    if len(unique_counts) > 1:
                        warnings.warn(f'Not all integrations same number of datapoints for {y_col}: {unique_counts}, '
                                      f'consider plotting "count"')

        if any([integrate_data_selector != 'all' for integrate_data_selector in integrate_data_selectors]):
            ax_legend = axs_waxs_xrf[included_plots[0]][0]
            handles, labels = ax_legend.get_legend_handles_labels()
            unique_labels, unique_indices = tools.list_get_unique_items_and_indices(labels)
            unique_handles = [handle for n, handle in enumerate(handles) if n in unique_indices]
            ax_legend.legend(
                unique_handles,
                unique_labels,
                ncols=len(integrate_data_selectors),
                loc='lower left',
                bbox_to_anchor=(0, 1.02),
            )

        for n, included_plot in enumerate(included_plots):
            if n < len(included_plots) - 1:
                # all blocks not last plot
                for ax in axs_waxs_xrf[included_plot]:
                    plt.setp(ax.get_xticklabels(), visible=False)
            else:  # last plot per block
                # last plot in last block set xlabel
                axs_waxs_xrf[included_plot][-1].set_xlabel(label_y_cell__mm)

        fig.align_ylabels(sum(list(axs_waxs_xrf.values()), []))

        export_and_set_title(
            title=f'integrated_meshes_{id_sample}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', ],
            export_folder=export_folder,
            fig_number=fig_number,
        )

        plt.show()

    return df_meshes_selected, df_positions_integrated


def meshes_integrated_zy(
        self: [pd.DataFrame],
        id_sample: str,
        prepare_data_meshes_integrated_return: Optional[list] = None,
        id_scans: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        cell_z_integrate_lims=None,
        update_dict_norm_excel=False,
        interactive_raw_data=False,
        set_title=True,
        export_plot=False,
        plot_template_style='singleColumn',
        #included_plots: Optional[list] = None,
        title_add='',
        map_colors=None,
        export_folder='08_mesh_maps',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
):
    if title_add == '' and export_plot:
        if waxs_name_peaks is not None or xrf_name_peaks is not None or included_plots is not None:
            raise ValueError('Give a title for specified plots')
    """
    included_plots_all_sorted = [
            'integrated',
            'max',
            'max_position',
            'count',
        ]

    if included_plots is None:
        included_plots = included_plots_all_sorted
    else:
        # sort input value
        included_plots = [val for val in included_plots_all_sorted if val in included_plots]
    """
    included_plots = ['integrated']

    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims,
        len_name_peaks=len(xrf_name_peaks)+len(waxs_name_peaks),
    )

    if prepare_data_meshes_integrated_return is None:
        prepare_data_meshes_integrated_return \
            = prepare_data_meshes_integrated(
                self=self,
                id_sample=id_sample,
                id_scans=id_scans,
                xrf_name_peaks=xrf_name_peaks,
                waxs_name_peaks=waxs_name_peaks,
                update_dict_norm_excel=update_dict_norm_excel,
                cell_z_integrate_lims=cell_z_integrate_lims,
        )

    (
        df_meshes_selected, df_positions_integrated,
        #xrf_name_peaks, waxs_name_peaks,
    ) = prepare_data_meshes_integrated_return

    df_positions_integrated_zy = self.integrate_along_y(
        id_sample=id_sample,
        id_scans=df_positions_integrated.index.get_level_values('id_scan').unique().values,
        df_positions_integrated=df_positions_integrated,
        xrf_name_peaks=xrf_name_peaks,
        waxs_name_peaks=waxs_name_peaks,
    ).rename(columns={'t_start_abs__min': 't_abs__min'})


    # color
    if map_colors is None:
        map_colors = 'tab20'
    if isinstance(map_colors, str):
        df_meshes_selected = df_meshes_selected.dataset.add_column('color', values=map_colors, ).return_dataset()
    else:
        df_meshes_selected.loc[:, 'color'] = map_colors[:len(df_meshes_selected.index)]

    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + waxs_name_peaks  # + ['spacer']
    n_ax_per_xrf_waxs = len(included_plots) + 1  # 5  # integrate, max, max_position, count, spacer

    axs_height_ratios_per_xrf_waxs = [1 if included_plot != 'count' else .5 for included_plot in included_plots] + [.5]
    # [1, 1, 1, 0.5, 0.5]  # ([1,] * (n_ax_per_xrf_waxs-1) + [.5, ]) * len(xrf_waxs_cols)
    n_ax___xrf_waxs = n_ax_per_xrf_waxs * len(xrf_waxs_cols)

    n_ax__env = 3  # temp, gas, EC, id_scan
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + axs_height_ratios_per_xrf_waxs * len(xrf_waxs_cols)
    # print(n_axs, len(axs_height_ratios))

    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = 1

    with plt.rc_context(plot.get_style(
            style=plot_template_style,
            add_margins={'left': 1, 'top': 0.5, 'right': 1.5},  # 'top': 0.3},
            #add_margins_between_subplots={'hspace': 0},
            increase_fig_height=n_axs / 3.5,
            interactive=True,
    )):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            n_axs, n_axs_width,
            # width_ratios=[1, 0.01, 0.1],
            height_ratios=axs_height_ratios,
        )

        axs = []

        # env_plots
        ax_Temp = fig.add_subplot(gs[len(axs), 0], sharex=axs[0] if len(axs) > 0 else None)
        axs += [ax_Temp]
        ax_Gas = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_Gas]
        ax_ec_pot = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        axs += [ax_ec_pot]
        ax_ec_cur = ax_ec_pot.twinx()  # fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        # axs+=[ax_ec_cur]
        plot_env_time(
            fig,
            self,
            id_sample,
            ax_Temp,
            ax_Gas,
            ax_ec_pot,
            ax_ec_cur,
            ax_Gas_legend=ax_Gas_legend,
        )
        #ax_id_scan = fig.add_subplot(gs[len(axs), 0], sharex=axs[0])
        #axs += [ax_id_scan]

        plot_meshes_selected_time(
            df_meshes_selected,
            ax_ec_pot,
            position= 'below',
            axs_inside = [ax_Temp, ax_Gas, ax_ec_pot],

        )
        """        
        df_meshes_selected.dataset.fill_between(
            x_col='t_abs__min',
            y_col=0,  #
            y2_col=1,  #
            data=df_meshes_selected_time_data,
            ax=ax_id_scan,
            axlabel_auto=False,
        )
        """
        # linescans
        axs_waxs_xrf = {}
        index_first_lcp = None
        # for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):
        #    id_sample, cell_y_round__mm = index
        #    df_scans_integrated

        """
        ax_id_scan.plot(
            df_scans_integrated.t_abs__min.values,
            df_scans_integrated.index.get_level_values('id_scan').values,
            #color='tab:blue',
            s=0.5,
            label=f'{row.land_channel}',
        )
        """
        axs_waxs_xrf = {included_plot: [] for included_plot in included_plots}

        for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
            # ax_integrated
            n_row = 0
            if 'integrated' in included_plots:
                ax_integrated = fig.add_subplot(
                    gs[n_ax__env + 1 + len(axs_waxs_xrf['integrated']) * n_ax_per_xrf_waxs + n_row, 0],
                    sharex=axs[0],
                    # sharey=axs_waxs_xrf[index_first_lcp]['integrated'][n_col] if len(axs_waxs_xrf[index_first_lcp]['integrated']) > n_col else None
                )  # if len(axs) > 0 else None)
                axs_waxs_xrf['integrated'] += [ax_integrated]
                n_row += 1
                ax_integrated.yaxis.offsetText.set_position((-0.2, 0))

                ax_integrated.text(
                    0.05, 0.9, label_element(xrf_waxs_col),  # esrf_data.element_name_from_column(xrf_waxs_col), #.split('_integrate_')[1],
                    # df_linescans_sample.loc[index, 'land_channel'],
                    horizontalalignment='left',
                    verticalalignment='top',
                    transform=ax_integrated.transAxes,
                    fontsize=8,
                    zorder=10,
                )
                #display(df_meshes_selected.columns.tolist())
                #display(df_positions_integrated_zy.columns.tolist())
                df_meshes_selected.dataset.plot(
                    x_col='t_abs__min',  # use from df_meshes_selected, not contained in df_positions_integrated_zy
                    y_col=xrf_waxs_col + '_integrate_z_integrate_y',  #
                    data=df_positions_integrated_zy,
                    ax=ax_integrated,
                    axlabel_auto=False,
                    marker='s',
                )
                ax_integrated.set_ylabel(label_intensity(col=xrf_waxs_col, dq_dE=True, dz=True, dy=True, au=True, nlines=2))  # label_2int_intensity_dzdy_au)

        for n, included_plot in enumerate(included_plots):
            if n < len(included_plots) - 1:
                # all blocks not last plot
                for ax in axs_waxs_xrf[included_plot]:
                    plt.setp(ax.get_xticklabels(), visible=False)
            else:  # last plot per block
                # last plot in last block set xlabel
                axs_waxs_xrf[included_plot][-1].set_xlabel('$t$ / s')

        fig.align_ylabels(sum(list(axs_waxs_xrf.values()), []))

        export_and_set_title(
            title=f'integrated_zy_meshes_{id_sample}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', ],
            export_folder=export_folder,
            fig_number=fig_number,
        )

        plt.show()

    return df_meshes_selected, df_positions_integrated_zy


def gs_plot_maps(
        self,
        id_sample,
        id_scans,
        name_peaks,
        fig,
        gs,
        n_plot_label,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        ax_with_boxes_below=None,
        rects=None,
        gs_kwargs=None,
        cell_z_integrate_lims=None,  #analysis_parameters.cell_z_integrate_lims,
        text_labels_outer=True,
        add_text_labels=None,
        xlims=None,
        ylims=None,
        return_axs_components=False,
):
    if add_text_labels is None:
        add_text_labels = ['element', 'land', 'land_text', 'interfaces', 'components', 'time_bar_top', 'time_bar_bottom', 'integrate_lims']
    #text_labels_outer = text_labels_outer and 'components' in add_text_labels
    if gs_kwargs is None:
        gs_kwargs = dict()
    if rects is None:
        rects = [None] * len(id_scans)
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(cell_z_integrate_lims, len(name_peaks))

    height_ratios = [1, ] * len(name_peaks)
    width_ratios = [1, ] * len(id_scans)
    if text_labels_outer:
        height_ratios[-1] = 1+gs_space_map_label_outer_landchannel
        width_ratios[0] = 1 + gs_space_map_label_outer_components

    gs_maps = gs.subgridspec(
        nrows=len(name_peaks),  # + (1 if text_labels_outer else 0),
        ncols=len(id_scans),  # + (1 if text_labels_outer else 0),
        height_ratios=height_ratios,  #[1, ] * len(name_peaks) + ([gs_space_map_label_outer_landchannel] if text_labels_outer else []),
        width_ratios=width_ratios,  #([gs_space_map_label_outer_components] if text_labels_outer else []) + [1, ] * len(id_scans),
        **gs_kwargs
    )

    axs_maps = []  # list of list with (n_row, n_col)
    caxs = []
    axs_components = []
    for n_row, name_peak in enumerate(name_peaks):
        axs_maps += [[]]
        print(f'Create maps for {name_peak}')
        for n_col, (id_scan, rect) in enumerate(zip(id_scans, rects)):

            gs_map = gs_maps[n_row, n_col].subgridspec(
                nrows=2 if text_labels_outer and n_row==len(name_peaks)-1 else 1,
                ncols=2 if text_labels_outer and n_col==0 else 1,
                height_ratios=[1, gs_space_map_label_outer_landchannel] if text_labels_outer and n_row == len(name_peaks)-1 else [1],
                width_ratios=[gs_space_map_label_outer_components, 1] if text_labels_outer and n_col == 0 else [1],
                hspace=0,
                wspace=0,
            )
            #ax = fig.add_subplot(gs_maps[n_row, n_col+1])
            ax_map = fig.add_subplot(gs_map[0,-1]) # upper and right
            axs_maps[n_row] += [ax_map]
            #print(n_row, n_col)

            # xlim/ylim before map --> placement of n_plot_label correctly
            if xlims is not None:
                ax_map.set_xlim(xlims)
            if ylims is not None:
                ax_map.set_ylim(ylims)

            ax_map, cax = plot_mesh_map(
                self,
                id_sample=id_sample,
                id_scan=id_scan,
                z_col=name_peak,  # 'fx_det0_norm_integrate_'+name_peak_base,
                fig=fig,
                ax=ax_map,
                # material='Ir',
                # cmap=cmc.batlow,  # 'viridis',
                # df_positions_meshes=df_positions_meshes,
                # switch_x_y=switch_x_y,
                # data_manipulation=data_manipulation,
                discard_col=name_peak + '_discard',
                # add_text_labels=add_text_labels,
                add_cbar=n_col == len(id_scans) - 1,
                add_text_labels=list(set(add_text_labels) & {
                    'element' if n_col == 0 else '',
                    'land' if not text_labels_outer else '',
                    'land_text' if n_row == len(
                     name_peaks) - 1 and not text_labels_outer else '',
                    'interfaces',
                    'components' if n_col == 0 and not text_labels_outer else '',
                    'time_bar_top' if n_row == 0 else '',
                    'time_bar_bottom' if n_row < len(name_peaks) - 1 else '',
                }),
                connection_lines_to_rect=rect,
                connection_lines_to_rects_ax=ax_with_boxes_below,
                connection_lines_to_rects_transform='data, axes',
                interface_which='individual',
                last_row=n_row == len(name_peaks) - 1,
            )
            #print(ax_map.get_xlim(), ax_map.get_ylim())


            if cax is not None:
                caxs += [cax]

            if cell_z_integrate_lims is not None and 'integrate_lims' in add_text_labels:
                if cell_z_integrate_lims[n_row] is not None:
                    ax_map.axhline(
                        y=cell_z_integrate_lims[n_row][0],  #-0.2,
                        linestyle='--',
                        color=color_map_selection,#'tab:orange',
                        zorder=100,
                    )
                    ax_map.axhline(
                        y=cell_z_integrate_lims[n_row][1],  #-0.09,
                        linestyle='--',
                        color=color_map_selection,#'tab:orange',
                        zorder=100,
                    )

            if n_col != 0 or text_labels_outer:
                ax_map.set_ylabel('')
                plt.setp(ax_map.get_yticklabels(), visible=False)
            else:
                n_plot_label = add_plot_label(ax_map, n_plot_label, x_offset=plot_label_x_offset, y_offset=plot_label_y_offset)
            if n_row < len(name_peaks) - 1 or text_labels_outer:
                ax_map.set_xlabel('')
                plt.setp(ax_map.get_xticklabels(), visible=False)
            if text_labels_outer:
                if n_row == len(name_peaks)-1:
                    gs_plot_label_land_outer(
                        fig=fig,
                        gs=gs_map[1,-1],  #gs_maps[-1, n_col + 1],
                        ax_parent=ax_map,
                        add_text_land=True,
                        add_text_channel=True,
                    )
                if n_col == 0:
                    ax_components, n_plot_label = gs_plot_label_component_outer(
                        self=self,
                        id_sample=id_sample,
                        id_scan=id_scans[0],
                        fig=fig,
                        gs=gs_map[0,0], ##gs_maps[n_row, 0],
                        n_plot_label=n_plot_label,
                        plot_label_x_offset=plot_label_x_offset,
                        plot_label_y_offset=plot_label_y_offset,
                        ax_parent=ax_map, #axs_maps[n_row][0],
                    )
                    axs_components += [ax_components]


    # cax alignment not working
    #print(caxs)
    #caxs_label_position = [cax.yaxis.label.get_position() for cax in caxs]
    #caxs_label_position_x = max([pos[0] for pos in caxs_label_position])
    #for cax, pos in zip(caxs, caxs_label_position):
    #    print((caxs_label_position_x, pos))
    #    cax.yaxis.set_label_coords(0, pos[1])

    if return_axs_components:
        print(axs_components)
        return axs_maps, n_plot_label, axs_components
    else:
        return axs_maps, n_plot_label


def gs_plot_envs(
        self,
        id_sample,
        fig,
        gs,
        include_env,
        n_plot_label,
        xlims,
        plot_label_only_first=False,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        ax_Gas_legend: Optional[dict] = None,
        x_label_top=True,
):
    if include_env is None:
        include_env = ['Gas']
    gs_env = gs.subgridspec(nrows=len(include_env), ncols=1)
    axs_env = []
    ax_Temp, ax_Gas, ax_ec_pot, ax_ec_cur, = None, None, None, None
    will_add_plot_label = True
    if 'Gas' in include_env:
        ax_Gas = fig.add_subplot(gs_env[len(axs_env), :])
        axs_env += [ax_Gas]
        if will_add_plot_label:
            n_plot_label = add_plot_label(ax_Gas, n_plot_label, y_offset=plot_label_y_offset, x_offset=plot_label_x_offset)
            will_add_plot_label = not plot_label_only_first
    if 'Temp' in include_env:
        ax_Temp = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
        axs_env += [ax_Temp]
        if will_add_plot_label:
            n_plot_label = add_plot_label(ax_Temp, n_plot_label, x_offset=plot_label_x_offset, )
            will_add_plot_label = not plot_label_only_first
    if 'EC' in include_env or 'EC_cur' in include_env or 'EC_curpot' in include_env:
        ax_ec_cur = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
        # ax_ec_cur = ax_ec_pot.twinx()
        axs_env += [ax_ec_cur, ]  # ax_ec_pot]
        if will_add_plot_label:
            n_plot_label = add_plot_label(ax_ec_cur, n_plot_label, x_offset=plot_label_x_offset, )
            will_add_plot_label = not plot_label_only_first
    if 'EC_curpot' in include_env:
        ax_ec_pot = ax_ec_cur.twinx()
    if 'EC_pot' in include_env:
        ax_ec_pot = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
        # ax_ec_cur = ax_ec_pot.twinx()
        axs_env += [ax_ec_pot, ]  # ax_ec_pot]
        if will_add_plot_label:
            n_plot_label = add_plot_label(ax_ec_pot, n_plot_label, x_offset=plot_label_x_offset, )
            will_add_plot_label = not plot_label_only_first
    # ax_Gas = fig.add_subplot(gs[1,:])

    if 'spacer' in include_env:
        ax_spacer = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
        axs_env += [ax_spacer, ]

    plot_env_time(
        fig, self, id_sample, ax_Temp=ax_Temp, ax_Gas=ax_Gas, ax_ec_pot=ax_ec_pot,
        ax_ec_cur=ax_ec_cur,
        tlim=xlims,
        ax_Gas_legend=ax_Gas_legend,
    )
    if xlims != None:
        axs_env[0].set_xlim(xlims)

    if x_label_top:
        axs_env[0].set_xlabel('$t$ / min')
        for ax in axs_env[1:]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')

        # ax_Gas.xaxis.set_ticks_position('top') # the rest is the same
        axs_env[0].tick_params(labelbottom=False, labeltop=True)
        axs_env[0].xaxis.set_label_position('top')
    else:
        axs_env[-1].set_xlabel('$t$ / min')
        for ax in axs_env[:-1]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')
    fig.align_ylabels(axs_env)

    return axs_env, n_plot_label


def gs_plot_env_maps(
        self,
        id_sample,
        id_scans,
        name_peaks,
        fig,
        gs,
        include_env,
        cell_z_integrate_lims=analysis_parameters.cell_z_integrate_lims,
        xlims=None,
        n_plot_label=0,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        ax_Gas_legend: Optional[dict] = None,
):
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(cell_z_integrate_lims, len(name_peaks))
    gs = gs.subgridspec(
        2,
        1,
        height_ratios=[0.5 * len(include_env), 1 * len(name_peaks)],
    )
    axs_env_maps = {}
    axs_env, n_plot_label = gs_plot_envs(
        self=self,
        id_sample=id_sample,
        fig=fig,
        gs=gs[0, 0],
        include_env=include_env,
        n_plot_label=n_plot_label,
        plot_label_x_offset=plot_label_x_offset,
        plot_label_y_offset=plot_label_y_offset,
        xlims=xlims,
        ax_Gas_legend=ax_Gas_legend,
    )
    axs_env_maps['env'] = axs_env
    ax_with_boxes_below = axs_env[-1]
    rects = plot_meshes_selected_time(
        self.df_scans.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
        )].copy(),
        ax=ax_with_boxes_below,
        axs_inside=axs_env,
        # alpha=0.3,
        position='below',
    )

    axs_maps, n_plot_label = gs_plot_maps(
        self=self,
        id_sample=id_sample,
        id_scans=id_scans,
        name_peaks=name_peaks,
        fig=fig,
        gs=gs[1, :],
        n_plot_label=n_plot_label,
        plot_label_x_offset=None,
        ax_with_boxes_below=ax_with_boxes_below,
        rects=rects,
        cell_z_integrate_lims=cell_z_integrate_lims,
    )
    axs_env_maps['maps'] = axs_maps
    return axs_env_maps, n_plot_label


def plot_env_maps(
        self,
        id_sample,
        id_scans,
        name_peaks,
        title_add,
        include_env=None,
        xlims=None,
        export_plot=False,
        export_folder='09_topic_analysis',
        fig_number=None,
        plot_style=None,
        fig_extra_rows=0,
        return_plot_style=False,
):
    if include_env is None:
        include_env = ['Gas']

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 0.3, 'right': 1, 'top': 1},
            add_margins_between_subplots={'hspace': 1.5, 'wspace': 0.5},
            increase_fig_height=2.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()
        n_plot_label = 0
        axs_env_maps, n_plot_label = gs_plot_env_maps(
            self=self,
            id_sample=id_sample,
            id_scans=id_scans,
            name_peaks=name_peaks,
            fig=fig,
            gs=gridspec.GridSpec(1,1)[0,0],
            include_env=include_env,
            xlims=xlims,
            n_plot_label=n_plot_label,
        )

        export_and_set_title(
            title=f'ameshes_{title_add}',
            fig=fig,
            set_title=False,
            export_plot=export_plot,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()

    return fig


def allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims: Optional[list],
        len_name_peaks: int,
        cell_z_integrate_lims_label: Optional[list] = None,
        id_sample: Optional[str] = None,
):
    if cell_z_integrate_lims_label is not None and id_sample is not None:
        if cell_z_integrate_lims is None:
            print(cell_z_integrate_lims_label)
            cell_z_integrate_lims = [analysis_parameters.dict_cell_z_integrate_lims[id_sample][label] for label in cell_z_integrate_lims_label]
            print(f'Set cell_z_integrate_lims based on label: {cell_z_integrate_lims_label} --> {cell_z_integrate_lims}')
        else:
            raise Exception('either input cell_z_integrate_lims or cell_z_integrate_lims_label!')
    elif cell_z_integrate_lims_label is not None and id_sample is None:
        warnings.warn('cell_z_integrate_lims_label no effect')

    return tools.allow_multiple_selectors(
        selectors=cell_z_integrate_lims,
        len_selectors_required=len_name_peaks,
        default_selector=[-np.inf, np.inf], #analysis_parameters.cell_z_integrate_lims,
        of_kind='cell_z_integrate_lims')
    """
    #print(cell_z_integrate_lims)
    if cell_z_integrate_lims is None:  # default
        cell_z_integrate_lims = analysis_parameters.cell_z_integrate_lims #None
    if not isinstance(cell_z_integrate_lims, list):
        raise ValueError(f"cell_z_integrate_lims must be list but is of type {type(cell_z_integrate_lims)}.")
    if not hasattr(cell_z_integrate_lims[0], '__iter__'):
        cell_z_integrate_lims = [cell_z_integrate_lims] * len_name_peaks
    if len(cell_z_integrate_lims) != len_name_peaks:
        raise ValueError(f"cell_z_integrate_lims must be same length as name_peaks"
                         f" but {len(cell_z_integrate_lims)} != {len_name_peaks}.")
    return cell_z_integrate_lims
    """


def plot_env_maps_integration(
        self,
        id_sample,
        id_scans,
        name_peaks,
        title_add,
        name_peaks_integrated=None,
        include_env=None,
        xlims=None,
        export_plot=False,
        cell_z_integrate_lims=None,#+analysis_parameters.cell_z_integrate_lims,
        cell_z_integrate_lims_label=None,
        increase_fig_height=1.5,
        export_folder='09_topic_analysis',
        fig_number=None,
        integration_box_x0=0.9,
        ax_integrated_multiple_as_cols=False,
        ax_integrated_width_in_maps=1,
        add_annotation_arrow=False,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
        ax_Gas_legend: Optional[dict] = None,
        map_text_labels_outer: bool = True,
        integrate_intensity_norm: bool = True,
        ax_integrated_ylim=None,
        plot_style=None,
        map_xlims=None,
        map_ylims=None,
):
    if include_env is None:
        include_env = ['Gas']
    if name_peaks_integrated is None:
        name_peaks_integrated = name_peaks
    #if str(name_peaks_integrated) != str(name_peaks) and hasattr(cell_z_integrate_lims[0], '__iter__'):
    #    raise NotImplementedError('multiple cell_z_integrate_lims with different name_peaks_integrated and name_peaks not supported')
    if len(name_peaks_integrated) != len(list(set(name_peaks_integrated))):
        raise NotImplementedError(
            'multiple cell_z_integrate_lims with name_peaks_integrated muliply same column not implemented.')
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims=cell_z_integrate_lims,
        len_name_peaks=len(name_peaks_integrated),
        cell_z_integrate_lims_label=cell_z_integrate_lims_label,
        id_sample=id_sample,
    )
    df_meshes_selected, df_positions_integrated, \
        = prepare_data_meshes_integrated(
        self=self,
        id_sample=id_sample,
        id_scans=id_scans,
        xrf_waxs_cols_integrate=name_peaks_integrated,
        # update_dict_norm_excel=update_dict_norm_excel,
        cell_z_integrate_lims=cell_z_integrate_lims,
        # integrate_data_selectors=integrate_data_selectors,
    )
    #df_meshes_selected.loc[:, 'color'] = analysis_parameters.df_meshes_style.color
    #df_meshes_selected.loc[:, 'id_map_roman'] = analysis_parameters.df_meshes_style.id_map_roman
    df_meshes_selected = df_meshes_selected.join(analysis_parameters.df_meshes_style, on=['id_sample', 'id_scan'])

    n_plot_label = 0
    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 0.4, 'right': 0.9, 'top': 0.8},
            add_margins_between_subplots={
                'hspace': 1.5,
                #'wspace': .5
            },
            increase_fig_height=increase_fig_height,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()

        if not ax_integrated_multiple_as_cols:
            width_ratios = [
                len(id_scans) - ax_integrated_width_in_maps,
                ax_integrated_width_in_maps
            ]
        else:
            width_ratios = [
                len(id_scans) - ax_integrated_width_in_maps * len(name_peaks_integrated)
                + gs_space_map_label_outer_components if map_text_labels_outer else 0,
                ax_integrated_width_in_maps * len(name_peaks_integrated)
            ]
        gs = gridspec.GridSpec(
            nrows=2,
            ncols=2,
            height_ratios=[
                0.5 * len(include_env) if len(include_env) > 1 else 1,
                1 * len(name_peaks)
            ],
            width_ratios=width_ratios
        )

        gs_envs = gs[0, 0].subgridspec(
            nrows=1 + (1 if map_text_labels_outer else 0),  # switch around for top
            ncols=1,
            height_ratios=[1] + ([gs_space_map_label_outer_landchannel] if map_text_labels_outer else []),
            hspace=0,
        )
        axs_align_ylabel = []
        axs_env, n_plot_label = gs_plot_envs(
            self=self,
            id_sample=id_sample,
            fig=fig,
            gs=gs_envs[0, 0],
            include_env=include_env,
            n_plot_label=n_plot_label,
            plot_label_only_first=True,
            plot_label_x_offset=plot_label_x_offset,
            plot_label_y_offset=plot_label_y_offset,
            xlims=xlims,
            ax_Gas_legend=ax_Gas_legend,
        )
        axs_align_ylabel += axs_env
        ax_with_boxes_below = axs_env[-1]
        rects = plot_meshes_selected_time(
            self.df_scans.loc[lambda df: (
                    (df.index.get_level_values('id_sample') == id_sample)
                    & (df.index.get_level_values('id_scan').isin(id_scans))
            )].copy(),
            ax=ax_with_boxes_below,
            axs_inside=axs_env,
            # alpha=0.3,
            position='below',
        )
        if not ax_integrated_multiple_as_cols:
            gs_maps_integrated = gs[0, 1].subgridspec(
                nrows=len(name_peaks_integrated) + (1 if map_text_labels_outer else 0),
                ncols=1,
                height_ratios=[1]*len(name_peaks_integrated) + ([gs_space_map_label_outer_landchannel] if map_text_labels_outer else []),
                hspace=0,
            )
        else:
            gs_maps_integrated = gs[0, 1].subgridspec(
                nrows= 1 + (1 if map_text_labels_outer else 0), # switch around for top
                ncols=len(name_peaks_integrated),
                height_ratios=[1] + ([gs_space_map_label_outer_landchannel] if map_text_labels_outer else []) ,
                hspace=0,
            )

        axs_integrated_label = []
        for n_row, name_peak in enumerate(name_peaks_integrated):

            gs_select_row, gs_select_col = (n_row, 0)
            if ax_integrated_multiple_as_cols:
                gs_select_row, gs_select_col = (n_row, 0)[::-1]
            ax_integrated = fig.add_subplot(
                gs_maps_integrated[
                    gs_select_row, # top #+1, if top
                    gs_select_col
                ])#, sharey=axs_integrated[0] if len(axs_integrated)>0 else None)


            name_peak_integrate = name_peak + '_integrate_z'
            if integrate_intensity_norm:
                name_peak_integrate_norm = name_peak_integrate + '_norm'
                df_positions_integrated.loc[:, name_peak_integrate_norm] = df_positions_integrated[name_peak_integrate] / df_positions_integrated[name_peak_integrate].max()

            df_meshes_selected.dataset\
                .add_column(
                    'label',
                    values=lambda df: df.id_map_roman,
                )\
                .plot(
                    x_col='cell_y__mm',
                    y_col=name_peak_integrate_norm if integrate_intensity_norm else name_peak_integrate,
                    data=df_positions_integrated,
                    ax=ax_integrated,
                    axlabel_auto=False,
                )
            #ax_integrated.legend(ncols=len(id_scans))
            ax_integrated.set_xlim(df_positions_integrated.cell_y__mm.agg(['min', 'max']).tolist() if map_xlims is None else map_xlims)
            #int_lim_label = ('@'+cell_z_integrate_lims_label[n_row]) if cell_z_integrate_lims_label is not None else ''
            ax_integrated.text(
                0.02, 0.95,
                label_element(
                    name_peak,
                    at_position=cell_z_integrate_lims_label[n_row] if cell_z_integrate_lims_label is not None else None
                ),
                #esrf_data.element_name_from_column(name_peak) + int_lim_label,
                transform=ax_integrated.transAxes, va='top', ha='left',
                fontsize=10,
                bbox=dict(
                    facecolor='white',
                    linewidth=0,
                    alpha=0.6,
                    pad=1,
                ),
            )

            if n_row == len(name_peaks_integrated)-1 or not ax_integrated_multiple_as_cols:
                ax_integrated.yaxis.set_label_position('right')
                ax_integrated.set_ylabel(
                    # r'$\int_{%.2f\ \mathrm{mm}}^{%.2f\ \mathrm{mm}} \mathrm{intensity}$ d$z$ / a.u.' %(min(cell_z_integrate_lims), max(cell_z_integrate_lims))
                    #label_int_intensity_dz_au
                    label_intensity(col=name_peaks_integrated, dq_dE=True, dz=True, au=True)
                )
                ax_integrated.tick_params(labelleft=False, labelright=True)
            else:
                plt.setp(ax_integrated.get_yticklabels(), visible=False)
            if not integrate_intensity_norm:
                ax_integrated.set_yticks([])
                """
                ax_integrated.tick_params(labelleft=False, labelright=True)
                ax_integrated.yaxis.set_label_position('right')
                ax_integrated.yaxis.offsetText.set_x(1.0)
                ax_integrated.yaxis.offsetText.set_horizontalalignment('left')
                """

            if map_text_labels_outer:
                plt.setp(ax_integrated.get_xticklabels(), visible=False)
                ax_integrated.set_xlabel('')
                if gs_select_row == 0:  ##len(name_peaks)-1:  # bottom # ==0: # top
                    ax_landchannel = gs_plot_label_land_outer(
                        fig,
                        gs=gs_maps_integrated[1, gs_select_col],
                        ax_parent=ax_integrated,
                        ax_parent_above=True,
                        xlabels=False, # True for top
                    )
                    ax_integrated.set_xlabel(label_y_cell__mm)
                    ax_integrated.xaxis.set_label_position('top')
                    ax_integrated.tick_params(labelbottom=False, labeltop=True)
                    axs_integrated_label += [ax_integrated]#ax_landchannel]
            else:
                axs_integrated_label += [ax_integrated]
                if gs_select_row == 0:
                    ax_integrated.set_xlabel(label_y_cell__mm)
                    ax_integrated.tick_params(labelbottom=False, labeltop=True)
                    ax_integrated.xaxis.set_label_position('top')
                else:
                    plt.setp(ax_integrated.get_xticklabels(), visible=False)
                    ax_integrated.set_xlabel('')

                plot_label_land(
                    ax=ax_integrated,
                    add_text=True,
                    grey_shade=0.6,
                )
            if ax_integrated_ylim is not None and integrate_intensity_norm:
                ax_integrated.set_ylim(ax_integrated_ylim)
            elif map_text_labels_outer:
                if n_row == len(name_peaks_integrated)-1:
                    ax_integrated.set_ylim(tools.get_lim_with_margin(
                        lim=ax_integrated.get_ylim(),
                        margin=[0.2, 0.25],
                    ))
                    """
                    sorting = None
                    if len(id_scans)==4:
                        sorting = [
                            [None, 0],
                            [None, 1],
                            [2,3],
                        ]
                    """
                    legend = ax_integrated.legend(
                        #, #ncols=2,
                        loc='lower right',
                        bbox_to_anchor=(1, 0),
                        borderaxespad=0.1,
                        handletextpad=0.4,  # 0.8
                        handlelength=1.2,  # 2.0
                        columnspacing=1.0,  # 2.0
                        ncols=len(id_scans),  # 4
                        #**tools.legend_sorting(ax_integrated, sorting=sorting)
                    )
                    #legend.get_frame().set_alpha(0)
                    #legend.get_frame().set_linewidth(0)
                else:
                    ax_integrated.set_ylim(tools.get_lim_with_margin(
                        lim=ax_integrated.get_ylim(),
                        margin=[0.05,0.2],
                    ))
                """
                ax_integrated.set_ylim([
                    ax_integrated.get_ylim()[0],
                    tools.get_lim_with_margin(
                        lim=ax_integrated.get_ylim(),
                        margin=0.15,
                    )[1]
                ]
                )
                """
            else:
                ax_integrated.set_ylim(
                    tools.get_lim_with_margin(
                        lim=ax_integrated.get_ylim(),
                        margin=0.15,
                    )
                )
        cell_z_integrate_lims_maps = cell_z_integrate_lims
        if len(name_peaks) > len(name_peaks_integrated):
            cell_z_integrate_lims_maps += [None] * (len(name_peaks) - len(name_peaks_integrated))
        axs_maps, n_plot_label, axs_components = gs_plot_maps(
            self=self,
            id_sample=id_sample,
            id_scans=id_scans,
            name_peaks=name_peaks,
            fig=fig,
            gs=gs[1, :],
            gs_kwargs=dict(hspace=0.05, wspace=0.02),
            n_plot_label=n_plot_label,
            plot_label_x_offset=plot_label_x_offset,
            ax_with_boxes_below=ax_with_boxes_below,
            rects=rects,
            cell_z_integrate_lims=cell_z_integrate_lims,
            text_labels_outer=map_text_labels_outer,
            xlims=map_xlims,
            ylims=map_ylims,
            return_axs_components=True,
        )
        axs_align_ylabel += axs_components

        # Annotation
        if add_annotation_arrow:
            color = color_map_selection#'tab:orange'#'white'
            for n, (cell_z_integrate_lim, axs_maps_row) in enumerate(zip(cell_z_integrate_lims, axs_maps)):
                ax_annotation = axs_maps_row[-1 if not ax_integrated_multiple_as_cols else -len(name_peaks_integrated)+n]
                y0, y1 = min(cell_z_integrate_lim), max(cell_z_integrate_lim)
                x0, x1 = integration_box_x0, integration_box_x0 + 0.1
                rect = patches.Rectangle(
                    (x0, y0),
                    width=x1-x0,
                    height=y1-y0,
                    transform=ax_annotation.transData,
                    fc=(0, 0, 0, 0),  # (0.4,0.4,0.4,0.2),
                    ec=color,
                    # linewidth=3,
                    # alpha=0.3,
                    # zorder=0
                    linestyle='--',
                    zorder=100,
                )
                ax_annotation.add_patch(rect)
                if n == 0 or ax_integrated_multiple_as_cols:
                    ax_annotation.text(
                        x=x1,
                        y=-0.04,
                        s=r'$\int \mathrm{i}$ d$z$ ',
                        ha='right',
                        va='center',
                        fontsize=6,
                        color=color,
                        zorder=100,
                    )
                    ylim_range = ax_annotation.get_ylim()
                    y2 = 0.07+n*(max(ylim_range) - min(ylim_range))*1.05 # increase length of arrow, *1.05 considering hspace
                    if n == 0:
                        y_diff_1 = y2 - y1
                    arrow_rad = 0.3 / ((y2-y1) / y_diff_1)  # 0.3 default, (...) = scaling_factor
                    arrow = patches.FancyArrowPatch(
                        posA=(x1,y1),
                        posB=(x0, y2),
                        arrowstyle='-|>',
                        connectionstyle=f'arc3,rad={arrow_rad}',  # curvature of the arrow
                        transform=ax_annotation.transData,#transforms.blended_transform_factory(ax.transData, ax.transAxes),
                        mutation_scale=15,
                        color=color,
                        linewidth=2,
                        clip_on=False,
                        zorder=100,
                    )
                    ax_annotation.add_patch(arrow)

        # label for ax_integrated at last (highest letter)
        for n, ax_integrated in enumerate(axs_integrated_label):
            if n==0 or ax_integrated_multiple_as_cols:
                n_plot_label = add_plot_label(
                    ax_integrated,
                    n_plot_label,
                    x_offset=-0.01,
                    y_offset=plot_label_y_offset,
                )
        fig.align_ylabels(axs_align_ylabel)

        export_and_set_title(
            title=f'ameshes_{title_add}',
            fig=fig,
            set_title=False,
            export_plot=export_plot,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()


def plot_env_maps_multiplerows(
        self,
        id_sample,
        id_scans,
        name_peaks,
        title_add,
        include_env=None,
        xlims=None,
        export_plot=False,
        cell_z_integrate_lims=analysis_parameters.cell_z_integrate_lims,
        increase_fig_height=1.5,
        maps_per_row=4,
        plot_style: Optional[dict] = None,
        export_folder='09_topic_analysis',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
):
    if include_env is None:
        include_env = ['Gas']
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(cell_z_integrate_lims, len(name_peaks))
    n_plot_label = 0
    rows_per_name_peak = int(len(id_scans) / maps_per_row) + len(id_scans) % maps_per_row

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 0.3, 'right': 1, 'top': 1},
            add_margins_between_subplots={'hspace': 1.5, 'wspace': 0.5},
            increase_fig_height=increase_fig_height,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()

        gs = gridspec.GridSpec(2, 1, height_ratios=[0.5 * len(include_env), 1 * len(name_peaks) * rows_per_name_peak])

        gs_env = gs[0, 0].subgridspec(nrows=len(include_env), ncols=1)
        axs_env = []
        ax_Temp, ax_Gas, ax_ec_pot, ax_ec_cur, = None, None, None, None
        if 'Gas' in include_env:
            ax_Gas = fig.add_subplot(gs_env[len(axs_env), :])
            axs_env += [ax_Gas]
            n_plot_label = add_plot_label(ax_Gas, n_plot_label, y_offset=0.08, )
        if 'Temp' in include_env:
            ax_Temp = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
            axs_env += [ax_Temp]
            n_plot_label = add_plot_label(ax_Temp, n_plot_label, )
        if 'EC' in include_env:
            ax_ec_cur = fig.add_subplot(gs_env[len(axs_env), :], sharex=axs_env[0] if len(axs_env) > 0 else None)
            # ax_ec_cur = ax_ec_pot.twinx()
            axs_env += [ax_ec_cur, ]  # ax_ec_pot]
            n_plot_label = add_plot_label(ax_ec_cur, n_plot_label, )
        # ax_Gas = fig.add_subplot(gs[1,:])

        plot_env_time(
            fig, self, id_sample, ax_Temp=ax_Temp, ax_Gas=ax_Gas, ax_ec_pot=ax_ec_pot, ax_ec_cur=ax_ec_cur,
            tlim=xlims,
            ax_Gas_legend=ax_Gas_legend,
        )
        if xlims != None:
            axs_env[0].set_xlim(xlims)
        axs_env[0].set_xlabel('$t$ / min')
        for ax in axs_env[1:]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.set_xlabel('')

        ax_with_boxes_below = axs_env[-1]
        rects = plot_meshes_selected_time(
            self.df_scans.loc[lambda df: (
                    (df.index.get_level_values('id_sample') == id_sample)
                    & (df.index.get_level_values('id_scan').isin(id_scans))
            )].copy(),
            ax=ax_with_boxes_below,
            axs_inside=axs_env,
            # alpha=0.3,
            position='below',
        )
        # ax_Gas.xaxis.set_ticks_position('top') # the rest is the same
        axs_env[0].tick_params(labelbottom=False, labeltop=True)
        axs_env[0].xaxis.set_label_position('top')

        gs_maps = gs[1:, :].subgridspec(nrows=len(name_peaks), ncols=len(id_scans))

        for n_row, name_peak in enumerate(name_peaks):
            gs_name_peak = gs_maps[n_row, :].subgridspec(nrows=rows_per_name_peak, ncols=maps_per_row)
            for n_col, (id_scan, rect) in enumerate(zip(id_scans, rects)):
                ax = fig.add_subplot(gs_name_peak[int(n_col / maps_per_row), int(n_col % maps_per_row)])#gs_maps([n_row, n_col])

                self.plot_mesh_map(
                    id_sample=id_sample,
                    id_scan=id_scan,
                    z_col=name_peak,  # 'fx_det0_norm_integrate_'+name_peak_base,
                    # material='Ir',
                    # cmap=cmc.batlow,  # 'viridis',
                    # df_positions_meshes=df_positions_meshes,
                    # switch_x_y=switch_x_y,
                    # data_manipulation=data_manipulation,
                    discard_col=name_peak + '_discard',
                    # add_text_labels=add_text_labels,
                    add_cbar=n_col % maps_per_row == maps_per_row - 1,
                    add_text_labels=[
                        'element' if n_col == 0 else '',
                        # 'time',
                        'land',
                        'land_text',
                        'interfaces',
                        'components' if n_col == 0 else '',
                        'time_bar_top' if n_row == 0 else '',
                        'time_bar_bottom' if n_row < len(name_peaks) - 1 else '',
                        # 'connection_lines' if n_row == 0 else '',
                    ],
                    connection_lines_to_rect=rect,
                    connection_lines_to_rects_ax=ax_with_boxes_below,
                    connection_lines_to_rects_transform='data, axes',
                    interface_which='individual',
                )

                ax.axhline(
                    y=cell_z_integrate_lims[n_row][0],  # -0.2,
                    linestyle='--',
                    color=color_map_selection,#'tab:orange',
                )
                ax.axhline(
                    y=cell_z_integrate_lims[n_row][1],  # -0.09,
                    linestyle='--',
                    color=color_map_selection,#'tab:orange',
                )
                if int(n_col % maps_per_row) != 0:  # n_col != 0:
                    ax.set_ylabel('')
                    plt.setp(ax.get_yticklabels(), visible=False)
                if ( #n_row < len(name_peaks) - 1
                    n_col + maps_per_row < len(id_scans) - 1
                ):
                    ax.set_xlabel('')
                    plt.setp(ax.get_xticklabels(), visible=False)
            if n_col == 0:
                n_plot_label = add_plot_label(
                    ax,
                    n_plot_label,
                    y_offset=0,
                )
        export_and_set_title(
            title=f'ameshes_{title_add}',
            fig=fig,
            set_title=False,
            export_plot=export_plot,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()


def compare_selected_WAXS_multi(
        self,
        id_sample: str,
        id_scans: list,
        xlim=None,
        ylim=None,
        plot_selected_positions: bool = True,
        plot_individual: bool = True,
        plot_difference: bool = True,
        selector_positions_multi: Optional[dict] = None,
        materials: Optional[list] = None,
        include_env: Optional[list] = None,
        title_add='',
        export_plot=False,
        export_folder='09_topic_analysis',
        fig_number: Optional[str] = None,
):
    #if ylim is None:
    #    ylim = [0.5e8, 2e8]
    #if xlim is None:
     #   xlim = [3.5, 5.5]

    if plot_selected_positions:
        fig, gs = plot_env_maps(
            self,
            id_sample=id_sample,
            id_scans=id_scans,  # [97, 151, 243, 315, 370],
            name_peaks=['intensity_integrate_PtC_4.53'],
            title_add='Pt_intensity_change',
            include_env=include_env,
            # xlims=[250,390],
            export_plot=False,
            export_folder='09_topic_analysis',
            plot_style=dict(
                increase_fig_height=2.5,
                add_margins_between_subplots={'hspace': 4},
            ),
            # fig_number = None,
            fig_extra_rows=1,
        )
        with plt.rc_context(plot.get_style()):
            id_scan_axes = {id_scan: ax for ax, id_scan in zip(fig.get_axes()[-len(id_scans)-1:-1], id_scans)}
            ax_waxs = fig.add_subplot(gs[2, :])

            list_positions_selectors = []
            for (id_scan, label), selector_values in selector_positions_multi.items():
                selector_positions = selector_values['selector']
                id_scan_axes[id_scan].plot(
                    'cell_y__mm', 'cell_z__mm',
                    data=self.df_positions.loc[lambda df: ((selector_positions(df)) & (df.index.get_level_values('id_scan') == id_scan))],
                    marker='.',
                    linestyle='',
                    color=selector_values['color'] if 'color' in selector_values.keys() else '',
                    #analysis_parameters.df_meshes_style.loc[(id_sample, id_scan), 'color'],
                )


                # load data

                df_positions_selector = self.df_positions.loc[lambda df: ((selector_positions(df)) & (df.index.get_level_values('id_scan') == id_scan))].copy()
                df_positions_selector_styles = pd.DataFrame.from_dict(selector_positions_multi, orient='index').loc[
                    [(id_scan, label)], lambda df: df.columns != 'selector']
                df_positions_selector_styles.index.names = ['id_scan', 'label']
                df_positions_selector = df_positions_selector\
                    .drop(columns=['color'], errors='ignore')\
                    .join(df_positions_selector_styles.reset_index('label'), on='id_scan')\
                    .assign(id_scan_label=lambda df: df.index.get_level_values('id_scan').astype(str)+'_'+df.label) \
                    .reset_index().set_index(['id_sample', 'id_scan_label', 'id_position'])
                print(f"{(id_scan, label)}: length {len(df_positions_selector.index)}" )
                #df_positions_selector.loc[:, 'color'] = selector_values['color'] if 'color' in selector_values.keys() else None
                #df_positions_selector.loc[:, 'label'] = selector_values['label'] if 'label' in selector_values.keys() else None
                #df_positions_selector.loc[:, 'id_scan_label'] = selector_values['label'] if 'label' in selector_values.keys() else None

                self.load_raw_data(
                    id_sample=id_sample,
                    id_scan=id_scan,
                    id_position=df_positions_selector.index.get_level_values('id_position').unique().tolist()
                )
                df_positions_selector = df_positions_selector \
                    .drop(columns=['q__A^-1', 'intensity', ], errors='ignore') \
                    .join(
                    self.df_positions.loc[:, ['q__A^-1', 'intensity', ]],
                    on=['id_sample', 'id_scan', 'id_position'],
                )

                #print(f"2: {(id_scan, label)}: length {len(df_positions_selector.index)}")
                list_positions_selectors += [df_positions_selector]
            df_positions_selectors = pd.concat(list_positions_selectors).sort_index()

            #display(df_positions_selectors)
            #display(df_positions_selectors['intensity'].isna().any())
            #return df_positions_selectors
            # plotting
            if plot_individual:
                df_positions_selectors \
                    .drop(columns=['color'], errors='ignore').join(analysis_parameters.df_meshes_style) \
                    .dataset.add_column(
                        'label',
                        values=['N2', 'H2N2'],
                        rowindexers=[
                            lambda df: (
                                    (df.index.get_level_values('id_scan') <= 243)
                                    & (df.index.get_level_values('id_position') == 526)
                            ),
                            lambda df: (
                                    (df.index.get_level_values('id_scan') >= 315)
                                    & (df.index.get_level_values('id_position') == 526)
                            ),
                        ],
                        # rowindexer_first_of_group='id_scan'
                    ) \
                        .plot(
                        x_col='q__A^-1',
                        y_col='intensity',
                        ax=ax_waxs,
                        alpha=0.5,
                    )

            id_waxs = np.arange(0, int(len(df_positions_selectors.loc[:, 'q__A^-1'].iloc[0])))

            df_averaged = df_positions_selectors.groupby(['id_sample', 'id_scan_label']).agg(
                    intensity_mean=pd.NamedAgg(column="intensity", aggfunc="mean"),
                    q__A_first=pd.NamedAgg(column="q__A^-1", aggfunc="first"),
                    #positions_count=pd.NamedAgg(column="q__A^-1", aggfunc="count"),
                )\
                .explode(column=['intensity_mean', 'q__A_first']) \
                .assign(id_waxs=list(id_waxs)*len(selector_positions_multi.keys())) \
                .set_index(['id_waxs', ], append=True) \
                .copy()
            """
            self.df_scans.loc[lambda df: (
                    (df.index.get_level_values('id_sample') == id_sample)
                    & (df.index.get_level_values('id_scan').isin(id_scans))
            )] \
            """
            df_positions_selectors \
                .groupby(['id_sample', 'id_scan_label'])[['id_scan', 'color', 'label']].first()\
                .join(analysis_parameters.df_meshes_style.id_map_roman, on=['id_sample', 'id_scan']) \
                .assign(label=lambda df: df.id_map_roman + ': ' + df.label)\
                .dataset\
                .plot(
                    x_col='q__A_first',
                    y_col='intensity_mean',
                    ax=ax_waxs,
                    data=df_averaged,
                    linewidth=1,
                    #label=selector_values['label'] if 'label' in selector_values.keys() else '',
                    # color='blue'
                )\
                .return_dataset()


            ax_waxs.legend()

            plt.setp(ax_waxs.get_yticklabels(), visible=False)
            ax_waxs.set_ylabel('intensity / a.u.')

            if ylim is not None:
                ax_waxs.set_ylim(ylim)
            if xlim is not None:
                ax_waxs.set_xlim(xlim)

            axr = None
            if plot_difference and len(id_scans) == 2:
                axr = ax_waxs.twinx()
                xlim_temp = ax_waxs.get_xlim()
                axr.hlines(
                    0,
                    xmin=xlim_temp[0],
                    xmax=xlim_temp[1],
                    linestyle='--', color='black',)
                ax_waxs.set_xlim(xlim_temp)
                #display(df_averaged)
                df_unstacked = df_averaged.unstack('id_scan')

                # Move 'id_scan' from first to second level in columns
                df_unstacked.columns = df_unstacked.columns.swaplevel(0, 1)
                df_unstacked = df_unstacked.sort_index(axis=1)  # Optional: sort for cleaner display

                df_difference = df_unstacked.loc[:, (id_scans[1])] - df_unstacked.loc[:, (id_scans[0])]
                df_difference.loc[:, 'q__A_first'] = df_unstacked.loc[:, (id_scans[1], 'q__A_first',)]

                #display(df_difference)
                axr.plot(
                    'q__A_first',
                    'intensity_mean',
                    data=df_difference,
                    color='black',
                    label='difference'
                )
                axr.set_ylabel('intensity_difference')

                df_difference_xview = df_difference.loc[lambda df: ((df.q__A_first > xlim_temp[0]) & (df.q__A_first < xlim_temp[1]))]
                axr.set_ylim(
                    tools.get_lim_with_margin(
                        lim=[min(0, df_difference_xview.intensity_mean.min()), max(0, df_difference_xview.intensity_mean.max())]
                    )
                )
            if materials is not None:
                if axr is None:
                    axr2 = ax_waxs.twinx()
                else:
                    axr2 = axr.twinx()
                df_waxs_lit_exp, df_waxs_lit_data = get_waxs_lit()
                df_waxs_lit_exp_selected = df_waxs_lit_exp.loc[lambda df: df.material.isin(materials)].copy()
                df_waxs_lit_exp_selected.dataset \
                    .add_column(
                        'label',
                        values=[
                            df_waxs_lit_exp_selected.material + ': ICSD ' + df_waxs_lit_exp_selected.icsd_id.astype(str),
                            # df_waxs_lit_exp_selected.material + ' (' + df_waxs_lit_exp_selected.source + ')',
                            df_waxs_lit_exp_selected.material,
                        ],
                        rowindexers=[
                            df_waxs_lit_exp_selected.icsd_id != '',
                            # df_waxs_lit_exp_selected.source.notna(),
                            df_waxs_lit_exp_selected.icsd_id == '',
                        ]
                    ) \
                    .plot(
                        x_col='q__A^-1',
                        y_col='intensity',
                        data=df_waxs_lit_data.sort_values(by=['id_diffract', 'q__A^-1']),
                        axlabel_auto=False,
                        ax=axr2
                    )
                # ax_lit.set_ylim([-0.1, 3])
                # ax_lit.set_xlim([0, 8])
                axr2.legend()

            fig.canvas.draw()

            export_and_set_title(
                title=f'ameshes_selected_waxs_{title_add}',
                fig=fig,
                set_title=False,
                export_plot=export_plot,
                export_format=['svg', 'png'],
                export_folder=export_folder,
                fig_number=fig_number,
            )
    return fig#selector_positions, jo, df_averaged, df_positions_selectors


def compare_selected_WAXS(
        self,
        id_sample: str,
        id_scans: list,
        xlim=None,
        ylim=None,
        plot_selected_positions: bool = True,
        name_peaks=None,
        plot_individual: bool = True,
        plot_difference: bool = True,
        selector_positions: callable = None,
        materials: Optional[list] = None,
        waxs_simulated: Optional[list] = None,
        waxs_simulated_colors: Optional[list] = None,
        include_env: Optional[list] = None,
        title_add='',
        export_plot=False,
        export_folder='09_topic_analysis',
        fig_number: Optional[str] = None,
        xlims=None,
        plot_style=None,
        plot_waxs_separated=False,
        waxs_add_fill_between=None,
        waxs_difference_ylim=None,
        ax_Gas_legend: Optional[dict] = None,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
):
    # if ylim is None:
    #    ylim = [0.5e8, 2e8]
    # if xlim is None:
    #   xlim = [3.5, 5.5]
    if name_peaks is None:
        name_peaks = ['intensity_integrate_PtC_4.53']
    if include_env is None:
        include_env = ['Gas']
    if selector_positions is None:
        def selector_positions(df):
            return (
                    (df.index.get_level_values('id_sample') == id_sample)
                    & (df.index.get_level_values('id_scan').isin(id_scans))
                    & (df.cell_y__mm > -0.2) & (df.cell_y__mm < 0.3)
                    # (df.cell_y__mm.isin([-0.13, -0.03,  0.07,  0.17,  0.27]))
                    & (df.cell_z__mm <= -0.179) & (df.cell_z__mm >= -0.181)
                # &(df.cell_z__mm.isin([-0.17, -0.18]))
            )

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={
                'left': 1,#0.5,
                'right': 2,
                'top': 1
            },
            add_margins_between_subplots={
                'hspace': 4.5, #3,
                'wspace': 0.5
            },
            increase_fig_height=3, #2.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            2 + int(plot_waxs_separated) + int(waxs_simulated is not None),
            1,
            height_ratios=(
                    [
                0.5 * len(include_env)  # envs
                    + (1 if plot_selected_positions else 0),  # maps
                 1 # WAXS
                          ]
              + [1] * int(plot_waxs_separated)
              + [1] * int(waxs_simulated is not None)
            )
        )

        n_plot_label = 0
        axs_align_ylabel = []
        if plot_selected_positions:
            axs_env_maps, n_plot_label = gs_plot_env_maps(
                self=self,
                id_sample=id_sample,
                id_scans=id_scans,  # [97, 151, 243, 315, 370],
                name_peaks=name_peaks,#['intensity_integrate_PtC_4.53'],
                fig=fig,
                gs=gs[0, 0],
                include_env=include_env,
                xlims=xlims,
                n_plot_label=n_plot_label,
                plot_label_x_offset=plot_label_x_offset,
                plot_label_y_offset=plot_label_y_offset,
            )
            axs_env_maps['maps'] = axs_env_maps['maps'][0]  # there is only one row, so slect the first and only one
            axs_align_ylabel += axs_env_maps['env']
            axs_align_ylabel += [axs_env_maps['maps'][0]]

            for ax, id_scan in zip(axs_env_maps['maps'], id_scans):
                ax.plot(
                    'cell_y__mm', 'cell_z__mm',
                    data=self.df_positions.loc[
                        lambda df: ((selector_positions(df)) & (df.index.get_level_values('id_scan') == id_scan))],
                    marker='.',
                    linestyle='',
                    color=analysis_parameters.df_meshes_style.loc[(id_sample, id_scan), 'color'],
                )
        else:
            axs_env, n_plot_label = gs_plot_envs(
                self=self,
                id_sample=id_sample,
                fig=fig,
                gs=gs[0, 0],
                include_env=include_env,
                n_plot_label=n_plot_label,
                plot_label_x_offset=plot_label_x_offset,
                plot_label_y_offset=plot_label_y_offset,
                xlims=xlims,
                ax_Gas_legend=ax_Gas_legend,
            )
            axs_align_ylabel += axs_env
            ax_with_boxes_below = axs_env[-1]
            rects = plot_meshes_selected_time(
                self.df_scans.loc[lambda df: (
                        (df.index.get_level_values('id_sample') == id_sample)
                        & (df.index.get_level_values('id_scan').isin(id_scans))
                )].copy(),
                ax=ax_with_boxes_below,
                axs_inside=axs_env,
                # alpha=0.3,
                position='below',
            )
        ax_waxs = fig.add_subplot(gs[1, :])
        n_plot_label = add_plot_label(ax_waxs, n_plot_label, )#x_offset=plot_label_x_offset )
        axs_align_ylabel += [ax_waxs]
        # load data
        df_positions_selected = self.df_positions.loc[lambda df: selector_positions(df)].copy()

        self.load_raw_data(
            id_sample=id_sample,
            id_scan=id_scans,
            id_position=df_positions_selected.index.get_level_values('id_position').unique().tolist()
        )

        # plotting
        if plot_individual:
            self.df_positions.loc[lambda df: selector_positions(df)] \
                .drop(columns=['color'], errors='ignore').join(analysis_parameters.df_meshes_style) \
                .dataset.add_column(
                'label',
                values=['N2', 'H2N2'],
                rowindexers=[
                    lambda df: (
                            (df.index.get_level_values('id_scan') <= 243)
                            & (df.index.get_level_values('id_position') == 526)
                    ),
                    lambda df: (
                            (df.index.get_level_values('id_scan') >= 315)
                            & (df.index.get_level_values('id_position') == 526)
                    ),
                ],
                # rowindexer_first_of_group='id_scan'
            ) \
                .plot(
                x_col='q__A^-1',
                y_col='intensity',
                ax=ax_waxs,
                alpha=0.5,
            )

        id_waxs = np.arange(0,
                            int(len(self.df_positions.loc[lambda df: selector_positions(df), 'q__A^-1'].iloc[0])))

        df_averaged = self.df_positions.loc[lambda df: selector_positions(df)].groupby(
            ['id_sample', 'id_scan']).agg(
            intensity_mean=pd.NamedAgg(column="intensity", aggfunc="mean"),
            q__A_first=pd.NamedAgg(column="q__A^-1", aggfunc="first"),
            # positions_count=pd.NamedAgg(column="q__A^-1", aggfunc="count"),
        ) \
            .explode(column=['intensity_mean', 'q__A_first']) \
            .assign(id_waxs=list(id_waxs) * len(id_scans)) \
            .set_index(['id_waxs', ], append=True) \
            .astype(float).copy()

        df_exp_waxs = self.df_scans.loc[lambda df: (
                (df.index.get_level_values('id_sample') == id_sample)
                & (df.index.get_level_values('id_scan').isin(id_scans))
        )] \
            .join(analysis_parameters.df_meshes_style) \
            .assign(label=lambda df: df.id_map_roman + ' averaged diffractogram') \
            .dataset \
            .plot(
                x_col='q__A_first',
                y_col='intensity_mean',
                ax=ax_waxs,
                data=df_averaged,
                linewidth=1,
                # color='blue'
            )\
            .return_dataset()

        if waxs_add_fill_between is not None:
            for fill_xlims in waxs_add_fill_between:
                #display(df_averaged.loc[lambda df: ((df.q__A_first >= min(fill_xlims)) & (df.q__A_first <= max(fill_xlims)))])
                df_exp_waxs.dataset.fill_between(
                    x_col='q__A_first',
                    y_col='intensity_mean',
                    y2_col=0,
                    ax=ax_waxs,
                    data=df_averaged.loc[lambda df: ((df.q__A_first >= min(fill_xlims)) & (df.q__A_first <= max(fill_xlims)))],
                    linewidth=0,
                    alpha=0.5,
                    # color='blue',
                    label='selected range to quantify water'
                )


        handles, labels = [], []
        if plot_waxs_separated:
            ax_waxs.legend()
        else:
            handles, labels = tools.add_legend_handle_label(handles, labels, *ax_waxs.get_legend_handles_labels())

        #plt.setp(ax_waxs.get_yticklabels(), visible=False)
        ax_waxs.set_ylabel(label_intensity(au=True))
        ax_waxs.set_xlabel(label_q_per_angstrom)

        if ylim is not None:
            ax_waxs.set_ylim(ylim)
        if xlim is not None:
            ax_waxs.set_xlim(xlim)

        ax_diff = None
        if plot_difference and len(id_scans) == 2:

            if plot_waxs_separated:
                ax_diff = fig.add_subplot(gs[2, :], sharex=ax_waxs)
                n_plot_label = add_plot_label(ax_diff, n_plot_label, )#x_offset=plot_label_x_offset)
                axs_align_ylabel += [ax_diff]
            else:
                ax_diff = ax_waxs.twinx()
            #plt.setp(ax_diff.get_yticklabels(), visible=False)
            xlim_temp = ax_waxs.get_xlim()
            ax_diff.hlines(
                0,
                xmin=xlim_temp[0],
                xmax=xlim_temp[1],
                linestyle='--', color='black', )
            ax_waxs.set_xlim(xlim_temp)
            # display(df_averaged)
            df_unstacked = df_averaged.unstack('id_scan')

            # Move 'id_scan' from first to second level in columns
            df_unstacked.columns = df_unstacked.columns.swaplevel(0, 1)
            df_unstacked = df_unstacked.sort_index(axis=1)  # Optional: sort for cleaner display

            df_difference = df_unstacked.loc[:, (id_scans[1])] - df_unstacked.loc[:, (id_scans[0])]
            df_difference.loc[:, 'q__A_first'] = df_unstacked.loc[:, (id_scans[1], 'q__A_first',)]

            # display(df_difference)
            ax_diff.plot(
                'q__A_first',
                'intensity_mean',
                data=df_difference,
                color='black',
                label=(
                    f'{df_exp_waxs.loc[(id_sample, id_scans[1]), "id_map_roman"]} '
                    + f'- {df_exp_waxs.loc[(id_sample, id_scans[0]), "id_map_roman"]} difference'
                    + (r'$\rightarrow$' if not plot_waxs_separated else '')
                )

            )
            if waxs_add_fill_between is not None:
                for fill_xlims in waxs_add_fill_between:
                    ax_diff.fill_between(
                        'q__A_first',
                        'intensity_mean',
                        y2=0,
                        data=df_difference.loc[
                            lambda df: ((df.q__A_first >= min(fill_xlims)) & (df.q__A_first <= max(fill_xlims)))],
                        linewidth=0,
                        alpha=0.5,
                        color='black',
                        # color='blue',
                        label='difference in amount water'
                    )

            ax_diff.set_ylabel(label_intensity(au=True, delta=True))
            ax_diff.set_xlabel(label_q_per_angstrom)
            if waxs_difference_ylim is not None:
                ax_diff.set_ylim(waxs_difference_ylim)
            else:
                df_difference_xview = df_difference.loc[
                    lambda df: (
                            (df.q__A_first > max(1,min(xlim)))  # do not consider xlims due to SAXS difference
                            & (df.q__A_first < max(xlim))
                    )]
                ax_diff.set_ylim(
                    tools.get_lim_with_margin(
                        lim=[min(0, df_difference_xview.intensity_mean.min()),
                             max(0, df_difference_xview.intensity_mean.max())]
                    ))
            handles, labels = tools.add_legend_handle_label(handles, labels, *ax_diff.get_legend_handles_labels())

        if materials is not None:
            if plot_waxs_separated and ax_diff is not None:
                axr2 = ax_diff.twinx()
            else:
                axr2 = ax_waxs.twinx()
            #else:
            #    axr2 = ax_diff.twinx()
            plt.setp(axr2.get_yticklabels(), visible=False)
            # for major ticks
            axr2.set_yticks([])
            # for minor ticks
            axr2.set_yticks([], minor=True)
            df_waxs_lit_exp, df_waxs_lit_data = get_waxs_lit(xlim=xlim,)
            df_waxs_lit_exp_selected = df_waxs_lit_exp.loc[lambda df: df.material.isin(materials)].copy()
            df_waxs_lit_exp_selected.dataset \
                .add_column(
                    'label',
                    values=[
                        df_waxs_lit_exp_selected.material + ': ICSD ' + df_waxs_lit_exp_selected.icsd_id.astype(str),
                        # df_waxs_lit_exp_selected.material + ' (' + df_waxs_lit_exp_selected.source + ')',
                        df_waxs_lit_exp_selected.material,
                    ],
                    rowindexers=[
                        df_waxs_lit_exp_selected.icsd_id != '',
                        # df_waxs_lit_exp_selected.source.notna(),
                        df_waxs_lit_exp_selected.icsd_id == '',
                    ]
                ) \
                .plot(
                    x_col='q__A^-1',
                    y_col='intensity',
                    data=df_waxs_lit_data.sort_values(by=['id_diffract', 'q__A^-1']),
                    axlabel_auto=False,
                    ax=axr2
                )
            # ax_lit.set_ylim([-0.1, 3])
            # ax_lit.set_xlim([0, 8])
            xlim_temp = ax_waxs.get_xlim()
            df_waxs_lit_data_xview = df_waxs_lit_data.loc[
                lambda df: (
                        (df['q__A^-1'] > max(1, xlim_temp[0]))  # do not consider xlims due to SAXS difference
                        & (df['q__A^-1'] < xlim_temp[1])
                )]
            axr2.set_ylim(
                tools.get_lim_with_margin(
                    lim=[min(0, df_waxs_lit_data_xview.intensity.min()),
                         max(0, df_waxs_lit_data_xview.intensity.max())]
                ))

            #axr2.legend()
            handles, labels = tools.add_legend_handle_label(handles, labels, *axr2.get_legend_handles_labels())

        if not plot_waxs_separated:
            ax_waxs.legend(
                handles,
                labels,
            )
        else:
            ax_diff.legend(
                handles,
                labels,
                loc='upper right',
                bbox_to_anchor=[0.99, 0.998],
            )


        if waxs_simulated is not None:

            exp_waxs_simulated = (
                pd.DataFrame(waxs_simulated, columns=['simulation_file'])
                .assign(
                    label=lambda df: df.simulation_file.str.replace('_', ': ').str.replace('nm', ' nm'),
                    color=waxs_simulated_colors,
                )
                .set_index('simulation_file')
            )

            list_waxs_simulated = []
            for simulated_file in waxs_simulated:
                df = pd.read_csv(paths.path_to_waxs_simulated / (simulated_file + '.csv'))
                df.loc[:, 'simulation_file'] = simulated_file
                list_waxs_simulated += [df.reset_index().set_index(['simulation_file', 'index'])]

            data_waxs_simulated = (
                pd.concat(list_waxs_simulated)
                .rename(columns={'I': 'intensity', 'Q': 'q__A^-1'})
            )

            ax_waxs_simulated = fig.add_subplot(gs[-1, :], sharex=ax_waxs)
            n_plot_label = add_plot_label(ax_waxs_simulated, n_plot_label, )  # x_offset=plot_label_x_offset)
            axs_align_ylabel += [ax_waxs_simulated]
            exp_waxs_simulated.dataset.plot(
                x_col='q__A^-1',
                y_col='intensity',
                data=data_waxs_simulated,
                axlabel_auto=False,
                ax=ax_waxs_simulated,
            )
            ax_waxs_simulated.legend(
                loc='upper right',
                bbox_to_anchor=[0.99, 0.998],
            )
            ax_waxs_simulated.set_yticks([])
            ax_waxs_simulated.set_ylabel(label_intensity(au=True))
            ax_waxs_simulated.set_xlabel(label_q_per_angstrom)


        fig.align_ylabels(axs_align_ylabel)
        #fig.align_ylabels([ax for ax in fig.get_axes() if ax.get_ylabel() in ['$E_\\mathrm{cell}$ / V','cell$_\\mathrm{z}$ / mm','intensity / a.u.',]])


        export_and_set_title(
            title=f'ameshes_selected_waxs_{title_add}',
            fig=fig,
            set_title=False,
            export_plot=export_plot,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )

        plt.show()
    return fig, df_averaged


def gs_plot_maps_integration_xy_bars(
        fig,
        gs,
        n_plot_label,
        self,
        id_sample,
        xrf_name_peaks=None,
        waxs_name_peaks=None,
        xrf_waxs_name_peaks=None,
        gs_kwargs=None,
        prepare_data_meshes_integrated_return=None,
        cell_z_integrate_lims=None,
        cell_z_integrate_lims_label=None,
        exclude_id_map=None,
        integrate_data_selectors_z=None,
        integrate_data_selectors_zy=None,
        hatches=None,
        hatch_labels=None,
        stacked=True,
):
    """

    Args:
        fig:
        gs:
        n_plot_label:
        self:
        id_sample:
        xrf_name_peaks:
        waxs_name_peaks:
        xrf_waxs_name_peaks:
        gs_kwargs:
        prepare_data_meshes_integrated_return:
        cell_z_integrate_lims:
        cell_z_integrate_lims_label:
        exclude_id_map:
        integrate_data_selectors_z:
            must be list of string with of same length as xrf_waxs_name_peaks
        integrate_data_selectors_zy:
            can be list of strings any length, will be stacked bars and same selections used for all xrf_waxs_name_peaks
            can be list of list then must have same length as xrf_waxs_name_peaks, inner lists will be stacked bars
        hatches:
            must be of the same shape as integrate_data_selectors_zy
    Returns:

    """
    if integrate_data_selectors_z is None:
        integrate_data_selectors_z = ['all'] * len(xrf_waxs_name_peaks)
    if integrate_data_selectors_zy is None:
        integrate_data_selectors_zy = ['all'] * len(xrf_waxs_name_peaks)
    if exclude_id_map is None:
        exclude_id_map = [1,2]
    if gs_kwargs is None:
        gs_kwargs = dict()
    if xrf_waxs_name_peaks is None:
        if waxs_name_peaks is None:
            waxs_name_peaks = ['intensity_integrate_' + name_peak_base for name_peak_base in
                               analysis_parameters.dict_waxs_peak_integration.keys()]
        if xrf_name_peaks is None:
            xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak_base for name_peak_base in
                              analysis_parameters.dict_xrf_peak_integration.keys()]
        xrf_waxs_name_peaks = [*xrf_name_peaks, *waxs_name_peaks]
    #print(xrf_waxs_cols_integrate)
    
    cell_z_integrate_lims = allow_multiple_cell_z_integrate_lims(
        cell_z_integrate_lims,
        len_name_peaks=len(xrf_waxs_name_peaks),
    )

    if prepare_data_meshes_integrated_return is None:
        prepare_data_meshes_integrated_return \
            = prepare_data_meshes_integrated(
            self=self,
            id_sample=id_sample,
            # id_scans=id_scans,  # all
            #xrf_name_peaks=xrf_name_peaks,
            #waxs_name_peaks=waxs_name_peaks,
            xrf_waxs_cols_integrate=xrf_waxs_name_peaks,
            # update_dict_norm_excel=update_dict_norm_excel,
            cell_z_integrate_lims=cell_z_integrate_lims,
            integrate_data_selectors=list(set(integrate_data_selectors_z)),
        )

    (
        df_meshes_selected, df_positions_integrated,
        # xrf_name_peaks, waxs_name_peaks,
    ) = prepare_data_meshes_integrated_return

    # might be required for integration_along_y
    df_positions_integrated = analysis_parameters.define_components(df_positions_integrated,
                                                                    include=['in_land_channel_edge', ])
    #display(df_positions_integrated.columns.tolist())

    xrf_waxs_name_peaks_integrate_z = []
    for col, integrate_data_selector in zip(xrf_waxs_name_peaks, integrate_data_selectors_z):
        if integrate_data_selector != 'all':
            xrf_waxs_name_peaks_integrate_z += [
                f'{col}_{integrate_data_selector}_integrate_z'
            ]
        else:
            xrf_waxs_name_peaks_integrate_z += [
                f'{col}_integrate_z'
            ]
    integrate_data_selectors_zy_multiple = tools.allow_multiple_selectors(
        selectors=integrate_data_selectors_zy,
        len_selectors_required=len(xrf_waxs_name_peaks_integrate_z),
        default_selector=['all'],
        of_kind='gs_plot_maps_integration_xy_bars integrate_data_selector_zy'
    )
    df_positions_integrated_zy = self.integrate_along_y(
        id_sample=id_sample,
        id_scans=df_positions_integrated.index.get_level_values('id_scan').unique().values,
        df_positions_integrated=df_positions_integrated,
        #xrf_name_peaks=xrf_name_peaks,
        #waxs_name_peaks=waxs_name_peaks,
        xrf_waxs_cols_integrate=xrf_waxs_name_peaks_integrate_z,
        integrate_data_selectors=integrate_data_selectors_zy_multiple,
    ).rename(columns={'t_start_abs__min': 't_abs__min'})

    # display(df_positions_integrated_zy)
    gs_bars = gs.subgridspec(nrows=len(xrf_waxs_name_peaks), ncols=1, **gs_kwargs)

    ax_all = plot.add_empty_subplot(fig, gs)
    ax_all.set_ylabel(label_intensity(col=xrf_waxs_name_peaks, dq_dE=True, dz=True, dy=True, au=True))  # label_2int_intensity_dzdy_au)
    ax_all.yaxis.set_label_coords(-0.1, 0.5)

    axs_integrated = []
    for n_row, (name_peak, name_peak_z, integrate_data_selectors_zy_name_peak) in enumerate(zip(
            xrf_waxs_name_peaks,
            xrf_waxs_name_peaks_integrate_z,
            integrate_data_selectors_zy_multiple)
    ):
        ax_integrated = fig.add_subplot(
            gs_bars[n_row, :],  # n_ax__env + 1 + len(axs_waxs_xrf['integrated']) * n_ax_per_xrf_waxs + n_row, 0],
            # sharex=axs[0],
            # sharey=axs_waxs_xrf[index_first_lcp]['integrated'][n_col] if len(axs_waxs_xrf[index_first_lcp]['integrated']) > n_col else None
        )  # if len(axs) > 0 else None)
        axs_integrated += [ax_integrated]
        # axs_waxs_xrf['integrated'] += [ax_integrated]
        # n_row += 1
        # ax_integrated.yaxis.offsetText.set_position((-0.2, 0))
        ax_integrated.yaxis.offsetText.set_horizontalalignment('right')
        ax_integrated.text(
            0.02, 0.95,
            label_element(name_peak, at_position=cell_z_integrate_lims_label[n_row] if cell_z_integrate_lims_label is not None else None),
            #esrf_data.element_name_from_column(name_peak),  # .split('_integrate_')[1],
            # df_linescans_sample.loc[index, 'land_channel'],
            horizontalalignment='left',
            verticalalignment='top',
            transform=ax_integrated.transAxes,
            fontsize=8,
            zorder=10,
        )
        # display(df_meshes_selected.columns.tolist())
        # display(df_positions_integrated_zy.columns.tolist())
        df_positions_integrated_zy_prepare = df_positions_integrated_zy \
            .join(analysis_parameters.df_meshes_style) \
            .loc[lambda df: ~df.id_map.isin(exclude_id_map)]\
            .assign(temp_stacking_bottom=0.)
        #prev_y_col = 0

        # complete bar
        name_peak_zy_all = f'{name_peak_z}_integrate_y'
        name_peak_zy_all_norm = f'{name_peak_zy_all}_norm'
        df_positions_integrated_zy_prepare.loc[:, name_peak_zy_all_norm] = df_positions_integrated_zy_prepare[
                                                                           name_peak_zy_all] / \
                                                                       df_positions_integrated_zy_prepare[
                                                                           name_peak_zy_all].max()
        #print(name_peak_zy_all_norm)

        name_peaks_zy = []
        for n_stacking, integrate_data_selector_zy_name_peak in enumerate(integrate_data_selectors_zy_name_peak):
            if integrate_data_selector_zy_name_peak != 'all':
                name_peaks_zy += [f'{name_peak_z}_{integrate_data_selector_zy_name_peak}_integrate_y_sumnormcount']
            else:
                continue

        name_peaks_zy_norm = []
        for n_stacking, name_peak_zy in enumerate(name_peaks_zy):
            #print(prev_y_col, name_peak_zy)
            #display(df_positions_integrated_zy_prepare.temp_stacking_bottom)
            name_peak_zy_norm = f'{name_peak_zy}_norm'
            #print('name_peak_zy_norm ', name_peak_zy_norm)
            # get height of subbar relative to max sum of all integrate_data_selectors
            #df_positions_integrated_zy_prepare.loc[:, name_peak_zy_norm] = df_positions_integrated_zy_prepare[name_peak_zy] / df_positions_integrated_zy_prepare[name_peaks_zy].sum(axis=1).max()
            # get height of subbar relative to height of summed bar
            #display(df_positions_integrated_zy_prepare[name_peaks_zy].sum(axis=1))
            #display(df_positions_integrated_zy_prepare[name_peak_zy_all_norm])
            df_positions_integrated_zy_prepare.loc[:, name_peak_zy_norm] = \
                df_positions_integrated_zy_prepare[name_peak_zy] \
                / df_positions_integrated_zy_prepare[name_peaks_zy].sum(axis=1) \
                * df_positions_integrated_zy_prepare[name_peak_zy_all_norm]
            name_peaks_zy_norm += [name_peak_zy_norm]

        if stacked:
            df_positions_integrated_zy_prepare \
                .dataset.bar(
                x_col='id_map_roman',
                sort_groups_by=['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII'],
                y_col=name_peak_zy_all_norm,  # name_peak_zy,  #
                bottom=0,  # 'temp_stacking_bottom',  # prev_y_col, #0 if n_stacking == 0 else
                ax=ax_integrated,
                axlabel_auto=False,
                # hatch=hatches[n_row][n_stacking] if hatches is not None else '',
                label='',
                # color='black',
                # marker='s',
            )
            for n_stacking, name_peak_zy_norm in enumerate(name_peaks_zy_norm):
                df_positions_integrated_zy_prepare = df_positions_integrated_zy_prepare\
                    .dataset.bar(
                        x_col='id_map_roman',
                        sort_groups_by=['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII'],
                        y_col=name_peak_zy_norm, #name_peak_zy,  #
                        bottom='temp_stacking_bottom',#prev_y_col, #0 if n_stacking == 0 else
                        ax=ax_integrated,
                        axlabel_auto=False,
                        hatch=hatches[n_row][n_stacking] if hatches is not None else '',
                        label='',
                    color=(0,0,0,0),# color given by all bar
                        # marker='s',
                    ).return_dataset()
                # init prev_y_col for next iteration
                df_positions_integrated_zy_prepare.loc[:, 'temp_stacking_bottom'] += df_positions_integrated_zy_prepare[name_peak_zy_norm]
                #prev_y_col = name_peak_zy
        else:
            #display(df_positions_integrated_zy_prepare)
            #return df_positions_integrated_zy_prepare
            y_col = f'{name_peak_z}_integrate_y_sumnormcount_ycellpos'
            a = df_positions_integrated_zy_prepare.set_index('id_map_roman', append=True).loc[:, name_peaks_zy_norm].stack().rename(
                y_col).to_frame().reset_index(
                'id_map_roman')
            # df_positions_integrated_zy_return
            a.index.names = ['id_sample', 'id_scan', 'ycellpos']
            a = (a
                 .join(df_positions_integrated_zy_prepare.color)
                 .join(
                    pd.DataFrame([name_peaks_zy_norm, hatches[n_row]], index=['ycellpos', 'hatch']).transpose().set_index('ycellpos'),
                    on='ycellpos'
                )
             )


            a.dataset.bar(
                x_col='id_map_roman',
                sort_groups_by=['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII'],
                y_col=y_col,
                # name_peak_zy_all_norm,  # name_peak_zy,  #
                bottom=0,  # 'temp_stacking_bottom',  # prev_y_col, #0 if n_stacking == 0 else
                ax=ax_integrated,
                axlabel_auto=False,
                #hatch=hatches[n_row][n_stacking] if hatches is not None else '',
                label='',
            )

        if hatch_labels is not None:
            if hatch_labels[n_row] is not None:
                legend = ax_integrated.legend(
                    handles=[plot.legend_handle_patch(hatch=hatch, fc='white', ec='black') for hatch in hatches[n_row]],
                    labels=hatch_labels[n_row],
                    ncols=len(hatch_labels[n_row]),
                    loc='upper right',
                    bbox_to_anchor=(1, 1.01),
                    handlelength=1.8,#2.0
                    handletextpad=0.6,#0.8
                    borderaxespad=0.1,#0.5
                    columnspacing=1.0,#2.0
                )
                legend.get_frame().set_alpha(0)
                ax_integrated.set_ylim([0, tools.get_lim_with_margin(ax_integrated.get_ylim(), margin=0.25)[1]])
        #ax_integrated.yaxis.offsetText.set_horizontalalignment('left')

        if n_row != len(xrf_waxs_name_peaks)-1:
            #plt.setp(ax_integrated.get_xticklabels(), visible=False)
            ax_integrated.set_xticks([])

    fig.align_ylabels([ax_all, ax_integrated])

    return axs_integrated, df_positions_integrated_zy_prepare


def plot_mesh_map(
        self,
        z_col: str,
        id_sample: Optional[str] = None,
        id_scan: Optional[int] = None,
        ax: Optional[matplotlib.axes.Axes] = None,
        fig: Optional[matplotlib.figure.Figure] = None,
        cax: Optional[matplotlib.axes.Axes] = None,
        set_title: bool = False,
        material_color_map: Optional[dict] = None,
        material: Optional[str] = None,
        cmap: Optional[str] = None,
        add_cbar: bool = True,
        #cbar_clim: Optional[list] = None,
        data_manipulation: Optional[callable] = None,
        discard_col: Optional[str] = None,
        df_positions_meshes: Optional[pd.DataFrame] = None,
        switch_x_y: bool = False,
        cmap_normalize: bool = True,
        cmap_ticks_minimal: bool = True,
        last_row: bool = False,
        **kwargs_labeling,
        #add_text_labels: Optional[list] = None,
        #connection_lines_to_rect: Optional[matplotlib.patches.Rectangle] = None,
        #connection_lines_to_rects_ax: Optional[matplotlib.axes.Axes] = None,
        #connection_lines_to_rects_transform: str = 'data, axes',
):
    if fig is None:
        fig = plt.gcf()
    if ax is None:
        ax = fig.gca()
    material_color_map = cell_beam_crossing.get_default_material_color_map(material_color_map)

    # data
    if df_positions_meshes is None:
        selector_df_position = self.selector_df_positions(id_sample, id_scan)

        df_positions_meshes = self.df_positions.loc[selector_df_position].reset_index().set_index(
            ['id_sample', 'id_scan', 'id_position_z', 'id_position_y']).sort_index()
        #display(df_positions_meshes)

        # X, Y for contour plots for example
        # X = d.df_positions_meshes.cell_y_round__mm.unstack().values
        # Y = d.df_positions_meshes.cell_z_round__mm.unstack().values

    def correct_extent_for_pixel_centered(x, y, Z):
        leny, lenx = Z.shape
        if leny != len(y.unique()):
            raise ValueError('plot y positions of map not clear')
        if lenx != len(x.unique()):
            raise ValueError('plot y positions of map not clear')
        x_start, x_end = x.min(), x.max()
        y_start, y_end = y.min(), y.max()

        dx = abs(x_end - x_start) / (lenx - 1)
        dy = abs(y_end - y_start) / (leny - 1)

        # Extent: from half a pixel before the first center to half after the last center
        #print(dx, x_start, x_end, lenx)
        return [
            x_start - dx / 2,
            x_end + dx / 2,
            y_start - dy / 2,
            y_end + dy / 2
        ]


    """
    extent = (
        df_positions_meshes.cell_y_round__mm.min(),
        df_positions_meshes.cell_y_round__mm.max(),
        df_positions_meshes.cell_z_round__mm.min(),
        df_positions_meshes.cell_z_round__mm.max(),
    )
    """

    if data_manipulation is not None:
        df_positions_meshes = data_manipulation(df_positions_meshes, discard_col=discard_col)
    elif discard_col is not None:
        if discard_col in df_positions_meshes.columns:
            df_positions_meshes.loc[lambda df: df[discard_col] == 1, z_col] = None
        else:
            print(f'{discard_col} not found, all data displayed.')

    Z = df_positions_meshes[z_col].unstack().values
    extent = correct_extent_for_pixel_centered(
        x=df_positions_meshes.cell_y_round__mm,
        y=df_positions_meshes.cell_z_round__mm,
        Z=Z,
    )

    if switch_x_y:
        Z = Z.transpose()
        extent = correct_extent_for_pixel_centered(
            y=df_positions_meshes.cell_y_round__mm,
            x=df_positions_meshes.cell_z_round__mm,
            Z=Z,
        )

    # layout
    if cmap is None:
        cmap = cmc.batlow  # 'viridis','viridis'
    elif cmap == 'material':
        if material in material_color_map.keys():
            cmap = cell_beam_crossing.alpha_colormap(material_color_map[material])
    #print(cmap)

    # limits
    cbar_clim = [np.nanmin(Z), np.nanmax(Z)]
    if z_col in self.h5_data_columns.col_name.values:
        row_h5_data_columns = self.h5_data_columns.loc[lambda df: df.col_name == z_col].iloc[0]
        if not np.isnan(row_h5_data_columns.cmap_min) and not np.isnan(row_h5_data_columns.cmap_max):
            cbar_clim = (row_h5_data_columns.cmap_min, row_h5_data_columns.cmap_max,)
    # normalize Z
    if cmap_normalize:
        # including 0 shift
        #Z = (Z - min(cbar_clim)) / (max(cbar_clim) - min(cbar_clim))
        #cbar_clim = (0, 1)
        Z = Z / max(cbar_clim)
        cbar_clim = [min(cbar_clim) / max(cbar_clim), 1]

    # draw map
    im = ax.imshow(
        Z,
        extent=extent,
        aspect='auto',
        cmap=cmap,
    )

    if add_cbar:
        if cax is None:
            # Create inset colorbar axis to the right with reduced height
            bbox = ax.get_position()  # Get bbox in figure fraction units (0–1)
            fig_width, fig_height = fig.get_size_inches()  # Figure size in inches
            ax_height__inch = bbox.height * fig_height  # Axes size in inches
            height_offset_text__inch = 0.15  # height_offset in inches
            if cmap_ticks_minimal:
                height_offset_text__inch = height_offset_text__inch*2

            cax = inset_axes(ax,
                             width=0.06,  # Width of colorbar
                             height=ax_height__inch - height_offset_text__inch,
                             loc='right',  # Place it to the right
                             bbox_to_anchor=(
                                 0.1,  # Shift a little to the right # default position is center
                                 0 if cmap_normalize or cmap_ticks_minimal else -height_offset_text__inch / 2 / ax_height__inch,
                                 1,
                                 1
                             ),
                             bbox_transform=ax.transAxes,
                             borderpad=0)

        cbar = fig.colorbar(
            im,
            ax=ax,
            cax=cax,
            label=label_intensity(col=z_col, au=not cmap_ticks_minimal, dq_dE=True),#label_intensity_au,#'\n'.join(z_col.split('_integrate_')[1].split('_')),
            #extend='max',
        )
        if cmap_ticks_minimal:
            cbar.set_ticks([])
            text_y_distance = 0.02
            cax.text(
                0.5, min(cbar_clim)-text_y_distance,# + (0.29 if last_row else 0),
                'min',
                ha='center',
                va='top',
                fontsize=6,
            )
            cax.text(
                0.5, max(cbar_clim)+text_y_distance,
                'max',
                ha='center',
                va='bottom',
                fontsize=6,
            )
        #print(f'{z_col}: cbar_clim {cbar_clim}')
        im.set_clim(cbar_clim)
        cbar.update_normal(im)

        #cbar.ax.yaxis.offsetText.set_position((4, 0))  # must be set after im.setclim(car_clim) !!
        cbar.ax.yaxis.offsetText.set_horizontalalignment('left')
        #else:
        #    warnings.warn('No colormap limits set.')
            # CS = ax.contour(
        #    X, Y, Z,
        # levels=15,
        # )
        # ax.clabel(CS, fontsize=10)
    else:
        im.set_clim(cbar_clim)

    if set_title and material is not None:
        ax.set_title(material, loc='right', y=0.8)


    ax.set_xlabel(label_y_cell__mm if not switch_x_y else label_z_cell__mm)
    ax.set_ylabel(label_z_cell__mm if not switch_x_y else label_y_cell__mm)

    plot_mesh_maps_label_text(
        ax,
        #add_text_labels=add_text_labels,
        element=esrf_data.element_name_from_column(z_col),
        which_waxs_xrf=esrf_data.which_waxs_xrf_from_column(z_col),
        time=df_positions_meshes.t_abs__min.mean(),  # time is mean
        id_sample=id_sample,
        id_scan=id_scan,
        #connection_lines_to_rect=connection_lines_to_rect,
        #connection_lines_to_rects_ax=connection_lines_to_rects_ax,
        #connection_lines_to_rects_transform=connection_lines_to_rects_transform,
        self=self,
        **kwargs_labeling
    )
    return ax, cax


def gs_plot_cmap_min_max(
        fig,
        gs_select,
        n_plot_label,
        x_col,
        df_positions=None,
        xlim=None,
        vlines=None,
        ylim=None,
        plot_label_x_offset=None,
        plot_label_y_offset=None,
):
    if ylim is None:
        ylim = [-0.35, 0.05]

    ax = fig.add_subplot(gs_select)

    if vlines is not None:
        dict_norm = dict(
            vmin=min(vlines),
            vmax=max(vlines)
        )
    else:
        dict_norm = dict(
            vmin=df_positions[x_col].min(),
            vmax=df_positions[x_col].max()
        )

    ax.scatter(
        x_col,
        'cell_z__mm',
        data=df_positions,
        s=1,
        c=x_col,
        cmap=cmc.batlow,
        norm=mcolors.Normalize(**dict_norm),
        #color='tab:blue',
        label='',
    )
    ax.scatter(
        x_col,
        'cell_z__mm',
        data=df_positions.loc[df_positions[x_col].idxmin()],
        s=1,
        color=(1/255, 25/255, 89/255),
        label='integrated peak',
    )
    if x_col + '_discard' in df_positions.columns:
        ax.scatter(
            x_col,
            'cell_z__mm',
            data=df_positions.loc[lambda df: df[x_col + '_discard'] == True],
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

    ax.set_ylabel(label_z_cell__mm)
    ax.set_xlabel(label_intensity_au)
    ax.legend()

    title = ('XRF' if x_col.startswith('fx') else 'WAXS') + ': ' + x_col.split('integrate_')[1]
    ax.set_title(title)

    n_plot_label = add_plot_label(
        ax,
        n_plot_label,
        x_offset=plot_label_x_offset,
        y_offset=plot_label_y_offset
    )
    return ax, n_plot_label


def plot_cmap_min_max(
        self,
        id_samples=None,
        waxs_name_peaks=None,
        xrf_name_peaks=None,
        plot_style=None,
        export_plot=False,
        export_folder='06_peak_integration',
        fig_number=None,
        only_map_data=False,
        ylim=None
):
    self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    xrf_waxs_cols = xrf_name_peaks + waxs_name_peaks  # + ([None] if len(xrf_name_peaks) % 2 == 1 else [])

    if id_samples is not None:
        df_positions = self.df_positions.loc[lambda df: df.index.get_level_values('id_sample').isin(id_samples)].copy()
    else:
        df_positions = self.df_positions.copy()

    if only_map_data:
        df_positions = df_positions.loc[lambda df: df.index.get_level_values('id_scan').isin(
            self.df_scans.loc[lambda df2: df2.title.str.startswith('amesh')].index.get_level_values('id_scan')
        )]

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 0.5, 'top': 1},
            add_margins_between_subplots={'hspace': 10, 'wspace': 3},
            increase_fig_height=len(xrf_waxs_cols)/2,
            interactive=False,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):

        fig = plt.figure()
        gs = gridspec.GridSpec(
            ncols=2,
            nrows=(
                #int(len(xrf_name_peaks)/2)
                #+ (1 if len(xrf_name_peaks) % 2 == 1 else 0)
                #+ int(len(waxs_name_peaks)/2)
                #+ (1 if len(waxs_name_peaks) % 2 == 1 else 0)
                int((len(waxs_name_peaks) + len(xrf_name_peaks)) / 2)
                + (1 if (len(waxs_name_peaks)+len(xrf_name_peaks)) % 2 == 1 else 0)
            ),
        )
        n_plot_label = 0
        for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
            if xrf_waxs_col is None:
                continue

            row = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
            if np.isnan(row.cmap_min):
                xlim=None
                hlines = None
                # continue
                print(f'Evaluate and fill excel for {xrf_waxs_col}')

            else:
                print(f'Chosen cmap_min and cmap_max in excel for {xrf_waxs_col}')
                xlim_size = row.cmap_max - row.cmap_min
                xlim = [row.cmap_min - xlim_size * 0.3, row.cmap_max + xlim_size * 0.4]
                hlines = [row.cmap_min, row.cmap_max]
                print(hlines)

            ax, n_plot_label = gs_plot_cmap_min_max(
                fig,
                gs_select=gs[n_col],
                n_plot_label=n_plot_label,
                x_col=xrf_waxs_col,
                xlim=xlim,
                ylim=ylim,
                vlines=hlines,
                df_positions=df_positions,
                plot_label_x_offset=-0.07,
                plot_label_y_offset=0.01,
            )  # ylim=ylim, hlines=hlines)

    export_and_set_title(
        title='cmap_limits',
        fig=fig,
        set_title=False,  # not satisfactory
        export_plot=export_plot,
        export_folder=export_folder,
        export_format=['svg', 'png'],
        fig_number=fig_number,
    )

    plt.show()


def linescans_comparison_env_change(
        self,
        id_sample,
        id_scan_change,
        prev_only_stab=True,
        **kwargs
):
    return linescans_comparison_env_change_multi(
        self=self,
        id_sample=id_sample,
        id_scan_changes=analysis_parameters.df_assign_id_scan__envChange.loc[id_sample].loc[:id_scan_change].iloc[
                        -2:].index.tolist(),  # previous + selected id_scan_change
        cmaps=['Blues', 'Oranges' ],
        cmaps_min=[0.2, 0.2, ],
        cmaps_max=[1, 1, ],
        stabs_only=[prev_only_stab, False, ],
        # id_scans_types=['', 'env_change'],
        id_scans_legend=['line scans before', 'line scans after'],
        **kwargs
    )


def linescans_comparison_env_change_multi(
        self,
        id_sample,
        id_scan_changes,
        cmaps: Optional[list] = None,
        cmaps_min: Union[int, list] = 0.2,
        cmaps_max: Union[int, list] = 0.8,
        stabs_only: Union[list, bool] = True,
        # id_scans_types: Union[str, list] = 'env_change',
        **kwargs,
):
    id_scan_changes = sorted(id_scan_changes)
    id_scans = []
    id_scans_types = []
    for n_scan_change, (id_scan_change, stab_only) in enumerate(zip(id_scan_changes, stabs_only)):
        """
        if stab_only:
            df_linescan_data_scan = df_linescan_data.loc[lambda df: (
                        (df.id_scan_last_change == id_scan_change)
                        & (df.id_scan_change_stab == True)
                )].copy()
        else:
            df_linescan_data_scan = df_linescan_data.loc[lambda df:
                        (df.id_scan_last_change == id_scan_change)
            ].copy()
        """
        id_scan_changes_next = \
        analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample)].loc[id_scan_change:, :].iloc[:2].index.values[
            -1]
        if id_scan_changes_next == id_scan_change:
            id_scan_changes_next = None
        if n_scan_change < len(id_scan_changes) - 1:
            if id_scan_changes[n_scan_change + 1] < id_scan_changes_next:
                id_scan_changes_next = id_scan_changes[
                    n_scan_change + 1]  # next selected if before next from df_assign_id_scan__envChange

        if any([(id_sample, id_scan_change) == item for item in
                analysis_parameters.df_assign_id_scan__envChange.index.values]):
            # (id_sample, id_scan_change) in analysis_parameters.df_assign_id_scan__envChange.index.values: # id_scan_change in df_linescan_data.id_scan_last_change.unique().values: #  analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample)].index.get_level_values('id_scan_change'):
            if stab_only:
                id_scans_types += ['env_stab']
                print(analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample, id_scan_change), 'stab'], id_scan_changes_next)
                id_scans += [list(
                    np.arange(analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample, id_scan_change), 'stab'],
                              id_scan_changes_next))]
            else:
                id_scans_types += ['env_change']
                id_scans += [list(np.arange(id_scan_change, id_scan_changes_next))]
        else:
            id_scans_types += ['']
            id_scans += [list(range(id_scan_change, id_scan_changes_next))]

    print(id_scans)
    return linescans_comparison(
        self=self,
        id_sample=id_sample,
        id_scans=id_scans,
        cmaps=cmaps,
        cmaps_min=cmaps_min,
        cmaps_max=cmaps_max,
        id_scans_types=id_scans_types,
        # stabs_only =[prev_only_stab, False,],
        **kwargs
    )


def linescans_comparison_map_stability(
        self,
        id_sample,
        id_scan,  # should be id_scan of map
        n_scans_prev_next=4,
        include_after_change=False,
        **kwargs
):
    print('map')
    if id_scan not in analysis_parameters.df_meshes_style.loc[(id_sample),].index.values:
        raise ValueError(f'id_scan {id_scan} is not a amesh')

    cmaps = ['Blues', 'tab:orange', 'Greens', 'Reds']
    cmaps_min = [0.2, 0, 0.2, 0.2, ]
    cmaps_max = [0.8, 1, 0.8, 0.8]

    # prev
    id_scan_changes_prev = \
    analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample)].loc[:id_scan, :].index.values[-1]
    id_scans_prev = self.df_scans.loc[(id_sample)].loc[:(id_scan)].iloc[
                    -n_scans_prev_next - 1:-1].index.tolist()  # [0]
    # id_scan-n_scans_prev_next#max(id_scan-n_scans_prev_next, id_scan_changes_prev)
    # self.df_scans.loc[(id_sample)].loc[max(id_scan-n_scans_prev_next, id_scan_changes_prev):id_scan]

    # next
    id_scans_next = self.df_scans\
                        .loc[(id_sample)]\
                        .loc[(id_scan + 1):]\
                        .loc[lambda df: df.t_start_abs__min < analysis_parameters.series_t_abs_expend__min.loc[id_sample]]\
                        .iloc[:n_scans_prev_next].index.tolist()  # .index[-1]
    # print(id_scans_next)

    id_scan_changes_nexts = analysis_parameters.df_assign_id_scan__envChange.loc[(id_sample)].loc[id_scan:,
                            :].index.values
    id_scan_changes_next = id_scan_changes_nexts[0] if len(id_scan_changes_nexts) > 0 else np.inf
    # id_scan+n_scans_prev_next#min(id_scan+n_scans_prev_next, id_scan_changes_next)
    id_scans_next_green = [id_scan for id_scan in id_scans_next if id_scan < id_scan_changes_next]
    id_scans_next_red = [id_scan for id_scan in id_scans_next if id_scan >= id_scan_changes_next]
    if not include_after_change:
        if len(id_scans_next_red) > 0:
            id_scans_next_red = []
            warnings.warn('Change after map is close, cut away some scans, reduced certainty about stability')

    # id_scan_changes = [id_scan_prev, id_scan, id_scan_next]
    # print(id_scan_changes)

    return linescans_comparison(
        cmaps=cmaps,  # [cmap_prev['cmap_name'], 'tab:orange', cmap_post['cmap_name']],
        cmaps_min=cmaps_min,  # [cmap_prev['cmap_min'], 0, cmap_post['cmap_min']],
        cmaps_max=cmaps_max,  # [cmap_prev['cmap_max'], 1, cmap_post['cmap_max']],
        id_sample=id_sample,
        # id_scan_changes=id_scan_changes, # previous + selecetd id_scan_change
        id_scans=[
            id_scans_prev,
            [id_scan],
            id_scans_next_green,
            id_scans_next_red
        ],
        id_scans_types=['', 'map', '', ''],
        id_scans_legend=['line scan pre', '2D-map', 'line scan post', 'line scan after env change'],
        self=self,
        **kwargs
    )


def get_colormap_norm(
        df,
        cmap_norm_col,
        cmap_name,
        cmap_min=0.2,
        cmap_max=1,
):
    if cmap_name in plt.colormaps():
        vals = df[cmap_norm_col]
        if cmap_min >= cmap_max:
            raise ValueError('cmap_min must be smaller than cmap_max')
        val_span_rel = (vals.max() - vals.min()) / (cmap_max - cmap_min)
        return dict(
            c=cmap_norm_col,
            cmap=cmap_name,
            norm=mcolors.Normalize(
                vmin=vals.min() - val_span_rel * (cmap_min - 0),
                vmax=vals.max() + val_span_rel * (1 - cmap_max),
            )
        )
    else:
        return dict(
            color=cmap_name
        )

class HandlerColormap(HandlerBase):
    """Legend handler that draws n evenly-spaced dots sampling a colormap range."""

    def __init__(self, cmap, num_dots=4, cmap_min=0.0, cmap_max=1.0, **kwargs):
        self.cmap = cmap
        self.num_dots = num_dots
        self.cmap_min = cmap_min
        self.cmap_max = cmap_max
        super().__init__(**kwargs)

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        dots = []
        for i in range(self.num_dots):
            t = i / (self.num_dots - 1)                          # 0 → 1
            cmap_t = self.cmap_min + t * (self.cmap_max - self.cmap_min)  # map into [cmap_min, cmap_max]
            color = self.cmap(cmap_t)
            x = xdescent + width * i / (self.num_dots - 1)
            y = ydescent + height / 2
            dot = plt.Line2D(
                [x], [y], marker=".", markersize=4,#fontsize * 0.8,
                color=color, linestyle="none", transform=trans
            )
            dots.append(dot)
        return dots

def linescans_comparison(
        id_sample: str,
        id_scans: list,  # id_scan_changes: list, # can contain id_scan of maps
        cmaps: Optional[list] = None,
        cmaps_min: Union[int, list] = 0.2,
        cmaps_max: Union[int, list] = 0.8,
        id_scans_types: Union[list, str] = '',
        id_scans_legend: Union[list, str] = '',
        self: Optional[pd.DataFrame] = None,
        df_linescans: Optional[pd.DataFrame] = None,
        land_channel_positions: Optional[list] = None,
        xrf_name_peaks: Optional[list] = None,
        waxs_name_peaks: Optional[list] = None,
        # discard_default_value: float = np.nan,
        linescans_min_rep=10,
        linescans_amesh_cell_y__mm_linking_round=1,
        # for 3_X5 amesh points not aligned with linescan positions --> rounding of 1 decimal required to include it to plot
        # dict_norm_default: Optional[dict] = None,  # dict(vmin=0, vmax=2e9),
        update_dict_norm_excel=False,
        print_scans_aggregation_report=True,
        cell_z_lim=None,
        interactive_raw_data=False,
        export_plot=False,
        set_title=False,
        title_add='',
        plot_style=None,
        export_folder='08_linescans',
        fig_number=None,
        ax_Gas_legend: Optional[dict] = None,
        tlim='auto',
        plot_label_x_offset=-0.11,
        plot_label_y_offset=None,
        ax_envs_height=1,
        linescan_ylim=1.2,
        linescan_broken_y=1.2,
        linescan_broken_axes=None,
        include_env=None,
        ax_id_scan_cmap_legend_handles=False,
        env_plot_label_only_first=False,
):
    if include_env is None:
        include_env = ['Gas', 'Temp', 'EC_cur', 'EC_pot', 'spacer']
    if linescan_broken_axes is None:
        linescan_broken_axes = []
    if waxs_name_peaks is None:
        waxs_name_peaks = ['intensity_integrate_' + name_peak for name_peak in
                           analysis_parameters.dict_waxs_peak_integration.keys()]
    if xrf_name_peaks is None:
        xrf_name_peaks = ['fx_det0_norm_integrate_' + name_peak for name_peak in
                          analysis_parameters.dict_xrf_peak_integration.keys()]  # ['fx_det0_Ir64']

    if self is None or df_linescans is None:
        self, df_linescans = linescans_prepare_data(
            print_scans_aggregation_report=print_scans_aggregation_report
        )
    if update_dict_norm_excel:
        self.h5_data_columns = pd.read_excel(paths.path_to_h5_data_columns_xlsx)

    if interactive_raw_data:
        raise NotImplementedError('Not implemented.')
        if not isinstance(land_channel_positions, list):
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be given')
        if len(land_channel_positions) != 1:
            raise NotImplementedError('With interactive_raw_data land_channel_positions must be of length 1')

    if cmaps is None:
        cmaps = [
                    'Blues', 'Oranges', 'Greens', 'Reds', 'Greys', 'Purples',
                    'YlOrBr', 'YlOrRd', 'OrRd', 'PuRd', 'RdPu', 'BuPu',
                    'GnBu', 'PuBu', 'YlGnBu', 'PuBuGn', 'BuGn', 'YlGn'][:len(id_scans)]
    if isinstance(cmaps_min, int) or isinstance(cmaps_min, float):
        cmaps_min = [cmaps_min] * len(id_scans)  # id_scan_changes)
    if isinstance(cmaps_max, int) or isinstance(cmaps_max, float):
        cmaps_max = [cmaps_max] * len(id_scans)
    if isinstance(id_scans_types, str):
        id_scans_types = [id_scans_types] * len(id_scans)

    if cell_z_lim is None:
        cell_z_lim = [0.1, -0.27]

    # define df_linescans_selected, df_linescan_data
    df_linescans_selected = df_linescans.loc[lambda df: (
            (df.count_scans > linescans_min_rep)
            & (df.index.get_level_values('id_sample') == id_sample)
    )].copy()

    if land_channel_positions is not None:
        if not isinstance(land_channel_positions, list):
            land_channel_positions = [land_channel_positions]
        df_linescans_selected = df_linescans_selected.loc[lambda df: (
            df.land_channel.isin(land_channel_positions)
        )]
    land_channel_positions = df_linescans_selected.land_channel.values
    print(f'land_channel_positions: {land_channel_positions}')
    df_linescans_selected.loc[:, 'cell_y__mm_roundSel'] = df_linescans_selected.apply(
        lambda row: np.round(row.cell_y__mm, linescans_amesh_cell_y__mm_linking_round)
                             if isinstance(row.cell_y__mm, float)
                             else np.round(row.cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round),
        axis=1
    )

    df_linescan_data = get_df_positions_env_change(
        _df_linescan_data=self.df_positions.copy(),
        id_sample=id_sample,
    )
    df_linescan_data = df_linescan_data\
        .loc[lambda df: df.index.get_level_values('id_scan').isin(sum(id_scans, []))] \
        .assign(
            cell_y__mm_round2=lambda df: df.cell_y__mm.round(2),
            cell_y__mm_roundSel=lambda df: df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round),
        ).loc[lambda df: df.cell_y__mm_roundSel.isin(df_linescans_selected.cell_y__mm_roundSel.values)
            #df_linescans_selected.index.get_level_values('cell_y_round__mm')
    ]  # downselect land channel positions

    # display(df_linescan_data)
    # tlim
    if isinstance(tlim, str):
        if tlim == 'auto':
            #print(df_linescan_data.loc[:, 't_abs__min']) --> if this is empty will lead to df_gas error
            tlim = tools.get_lim_with_margin(
                lim=df_linescan_data.loc[:, 't_abs__min'].agg(['min', 'max']).tolist(),
                margin=0.1,
            )
        else:
            tlim = None
    # print(tlim)
    # tchange = df_linescan_data.loc[lambda df: df.pre0post1 == 1].iloc[0].t_abs__min  # roughly from start of scan not from event

    # Number ox fig.axes
    xrf_waxs_cols = xrf_name_peaks + list(waxs_name_peaks)  # + ['spacer']
    n_ax___xrf_waxs = len(xrf_waxs_cols)

    n_ax__env = 4  # temp, gas, EC, id_scan
    n_axs = n_ax__env + 1 + n_ax___xrf_waxs
    axs_height_ratios = [0.5, ] * n_ax__env + [0.5] + [1, ] * n_ax___xrf_waxs
    if interactive_raw_data:
        n_axs += 2
        axs_height_ratios += [0.2, 1.5]
    # print(n_ax__env, '+', n_ax___xrf_waxs, '=', n_ax__env + n_ax___xrf_waxs)

    n_axs_width = len(land_channel_positions)

    plot_style = tools.get_default_dict(
        dict_default=dict(
            style='doubleColumnJoule',
            add_margins={'left': 1, 'top': 0.8, 'right': 1},  # 'top': 0.3},
            add_margins_between_subplots={'hspace': 2, 'wspace': 2.8},
            increase_fig_height=1.5,  # n_axs / 3.5,
            interactive=True,
        ),
        dict_user=plot_style
    )

    with plt.rc_context(plot.get_style(**plot_style)):
        fig = plt.figure()
        gs = gridspec.GridSpec(
            2, 2,
            width_ratios=[1, 2],
            height_ratios=[ax_envs_height, 1 - ax_envs_height]
            # n_axs, n_axs_width,
            # height_ratios=axs_height_ratios,
        )
        title_base = None
        n_plot_label = 0

        # env_plots
        axs_env, n_plot_label = gs_plot_envs(
            self=self,
            id_sample=id_sample,
            fig=fig,
            gs=gs[0, 0],
            include_env=include_env,
            n_plot_label=n_plot_label,
            plot_label_only_first=env_plot_label_only_first,
            plot_label_x_offset=plot_label_x_offset,
            plot_label_y_offset=plot_label_y_offset,
            xlims=tlim,
            ax_Gas_legend=ax_Gas_legend,
            x_label_top=True,
        )
        ax_id_scan = axs_env[-1]
        ax_id_scan.set_ylabel('id_scan')
        #ax_id_scan.legend(fontsize=4, ) # later
        ax_id_scan.set_ylim(tools.get_lim_with_margin(
            lim=[
                df_linescan_data.index.get_level_values('id_scan').min(),
                df_linescan_data.index.get_level_values('id_scan').max()
            ],
            margin=0.1
        ))
        # ax_id_scan.set_ylim([-1, 0])
        if not env_plot_label_only_first:
            n_plot_label = add_plot_label(
                ax_id_scan, n_plot_label,
                x_offset=plot_label_x_offset,
                y_offset=plot_label_y_offset,
            )

        # linescans
        gs_waxs_xrf = gs[:, 1].subgridspec(
            nrows=len(xrf_waxs_cols)+1,
            ncols=len(df_linescans_selected.index),
            height_ratios=[1.0]*len(xrf_waxs_cols)+[0.4],
            hspace=0,
            wspace=0,
        )
        ax_waxs_xrf_all = plot.add_empty_subplot(fig, gs_waxs_xrf[:, :])
        ax_waxs_xrf_all.set_ylabel(label_intensity(col=xrf_waxs_cols, dq_dE=True, au=True))
        ax_waxs_xrf_all.set_xlabel(label_z_cell__mm)

        axs_waxs_xrf = {}
        id_scan_legend_entries = []
        for n_scan_change, (cmap, cmap_min, cmap_max, id_scans_selected, id_scan_type) \
                in enumerate(zip(cmaps, cmaps_min, cmaps_max, id_scans, id_scans_types)):  # id_scan_changes

            # id_scans_selected = id_scans[id_scan_change]

            df_linescan_data_scan = df_linescan_data.loc[
                lambda df: df.index.get_level_values('id_scan').isin(id_scans_selected)].copy()
            df_linescan_data_scan.loc[:, 'id_scan_color'] = df_linescan_data_scan.index.get_level_values('id_scan')
            # display(df_linescan_data_scan)
            if len(df_linescan_data_scan.index) == 0:
                warnings.warn(f'No id_scans selected for {id_scan_type} id_scans_selected = {id_scans_selected}')
                continue

            cmap_norm = get_colormap_norm(
                df=df_linescan_data_scan,
                cmap_norm_col='id_scan_color',
                cmap_name=cmap,
                cmap_min=cmap_min,
                cmap_max=cmap_max,
            )
            # print(cmap_norm)
            label=''
            if id_scans_legend is not None:
                label = id_scans_legend[n_scan_change]
                notexact_cell_y = len(df_linescan_data.cell_y__mm_round2.unique()) != len(df_linescan_data.cell_y__mm_roundSel.unique())#  loc[lambda df: df.cell_y__mm_round2 != df.cell_y__mm_roundSel].index) > 0
                if notexact_cell_y:
                    #print(", ".join(df_linescan_data_scan.cell_y__mm_round2.unique().astype(str)))
                    label += rf' @ $y_\mathrm{{cell}}=$ {"; ".join(np.sort(df_linescan_data_scan.cell_y__mm_round2.unique()).astype(str))} mm'

            ax_id_scan.scatter(
                't_abs__min',
                # 'cell_y__mm', #
                'id_scan_color',  #
                # c='id_scan_color',  #'t_abs__min',
                data=df_linescan_data_scan,  # .reset_index(),
                s=0.5,
                # cmap=cmc.batlow,#'viridis',
                # norm=norm,
                **cmap_norm,
                label=label,#id_scans_legend[n_scan_change] if id_scans_legend is not None else '',
            )
            #label = label
            if ax_id_scan_cmap_legend_handles:
                if cmap in mpl.colormaps:
                    proxy = plt.Line2D([], [])  # invisible; only the handler matters
                    handler_map = {
                        proxy: HandlerColormap(
                            mpl.colormaps[cmap],
                            num_dots=4,
                            cmap_min=cmap_min,
                            cmap_max=cmap_max
                        )
                    }
                #else:
                # not working
                #    proxy = plt.Line2D([], [], marker='.', markersize=0.5, color=cmap)
                #    handler_map = {proxy: HandlerLine2D()}
                id_scan_legend_entries += [[proxy, label, handler_map]]

            for n_lcp, (index, row) in enumerate(df_linescans_selected.iterrows()):

                # df_linescan_data_selected --> df_linescan_data_scan_lcp
                """
                df_linescan_data_scan_lcp = df_linescan_data_scan.loc[lambda df: (
                    (df.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round) ==
                     (
                         row.cell_y__mm.round(linescans_amesh_cell_y__mm_linking_round)
                         if isinstance(row.cell_y__mm, float)
                         else np.round(row.cell_y__mm[0], linescans_amesh_cell_y__mm_linking_round)
                     )
                     )
                )]
                """
                df_linescan_data_scan_lcp = df_linescan_data_scan\
                    .loc[lambda df:df.cell_y__mm_roundSel == row.cell_y__mm_roundSel]\
                    .reset_index().set_index(['id_sample', 'cell_y__mm', 'id_scan', 'id_position'])

                if n_lcp not in axs_waxs_xrf.keys():
                    axs_waxs_xrf[n_lcp] = {}
                for n_col, xrf_waxs_col in enumerate(xrf_waxs_cols):
                    # define ax
                    if n_col not in axs_waxs_xrf[n_lcp].keys():
                        if xrf_waxs_col not in linescan_broken_axes:
                            ax_linescan = fig.add_subplot(
                                gs_waxs_xrf[len(axs_waxs_xrf[n_lcp]), n_lcp],
                                # n_ax__env + 1 + len(axs_waxs_xrf[n_lcp] )
                                sharex=axs_waxs_xrf[n_lcp][0][0] if len(axs_waxs_xrf[n_lcp]) > 0 else None,
                                sharey=axs_waxs_xrf[0][n_col][0] if len(axs_waxs_xrf[0]) > n_col else None
                            )  # if len(axs) > 0 else None)
                            ax_linescan_zoomed = None
                        else:
                            gs_linescan_broken_axes = gs_waxs_xrf[len(axs_waxs_xrf[n_lcp]), n_lcp].subgridspec(
                                nrows=2,
                                ncols=1,
                                hspace=0.1,
                            )
                            ax_linescan = fig.add_subplot(
                                gs_linescan_broken_axes[0, 0],
                                sharex=axs_waxs_xrf[n_lcp][0][0] if len(axs_waxs_xrf[n_lcp]) > 0 else None,
                                sharey=axs_waxs_xrf[0][n_col][0] if len(
                                    axs_waxs_xrf[0]) > n_col else None
                            )
                            ax_linescan_zoomed = fig.add_subplot(
                                gs_linescan_broken_axes[1, 0],
                                sharex=ax_linescan,
                                sharey=axs_waxs_xrf[0][n_col][1] if len(
                                    axs_waxs_xrf[0]) > n_col else None
                            )
                            plot.combine_broken_axes(
                                ax_linescan,
                                ax_linescan_zoomed,
                                broken_ratio=1,
                                broken_axis='y',
                            )
                        axs_waxs_xrf[n_lcp][n_col] = [ax_linescan, ax_linescan_zoomed]

                        n_plot_label = add_plot_label(
                            ax_linescan, n_plot_label,
                            # x_offset=0.05,
                            # y_offset=-0.01,#plot_label_y_offset,
                            outside_ax=False,
                        )

                        # text
                        if n_col == 0:
                            equal_sign = r'\approx' if notexact_cell_y else '='
                            ax_linescan.text(
                                0.5, 1.02,
                                row.land_channel.split("_")[0] + r' @ $y_\mathrm{cell}' + equal_sign +'$ ' + str(index[1]) + ' mm',
                                # df_linescans_sample.loc[index, 'land_channel'],
                                horizontalalignment='center',
                                verticalalignment='bottom',
                                transform=ax_linescan.transAxes,
                                fontsize=8,
                            )

                        if n_lcp == len(df_linescans_selected.index) - 1:
                            ax_linescan.text(
                                0.95, 0.9, label_element(xrf_waxs_col),  # .split('_integrate_')[1],
                                # df_linescans_sample.loc[index, 'land_channel'],
                                horizontalalignment='right',
                                verticalalignment='top',
                                transform=ax_linescan.transAxes,
                                fontsize=8,
                            )

                        # if n_lcp == 0:
                        # ax.set_ylabel(label_intensity(col=xrf_waxs_col, dq_dE=True, au=True))

                    else:
                        ax_linescan, ax_linescan_zoomed = axs_waxs_xrf[n_lcp][n_col]


                    row_h5_data_columns = self.h5_data_columns.loc[lambda df: df.col_name == xrf_waxs_col].iloc[0]
                    xrf_waxs_col_norm = f'{xrf_waxs_col}_norm'
                    df_linescan_data_scan_lcp.loc[:, xrf_waxs_col_norm] = (
                            (df_linescan_data_scan_lcp[xrf_waxs_col] - row_h5_data_columns.cmap_min)
                            / (row_h5_data_columns.cmap_max - row_h5_data_columns.cmap_min)
                    )

                    # Scatter plot on the axis
                    for ax in [ax_linescan, ax_linescan_zoomed]:
                        if ax is None:
                            continue
                        ax.yaxis.offsetText.set_position((-0.3, 0))
                        if n_lcp != 0:
                            plt.setp(ax.get_yticklabels(), visible=False)
                            # ax.yaxis.get_offset_text().set_visible(False)
                        # else:
                        #    print(ax.yaxis.get_offset_text())
                        if n_col < len(xrf_waxs_cols) - 1:
                            plt.setp(ax.get_xticklabels(), visible=False)
                        # else:
                        #    ax.set_xlabel(label_z_cell__mm)
                        scatter = ax.scatter(
                            'cell_z__mm',
                            xrf_waxs_col_norm,  #
                            # c='id_scan_color',  #'t_abs__min',  # 'tab:blue',#'t_abs__min',
                            data=df_linescan_data_scan_lcp.loc[lambda df: ~(df[xrf_waxs_col + '_discard'] == True)],
                            s=0.5,
                            # cmap=cmc.batlow,#'viridis',
                            # norm=norm,
                            **cmap_norm
                        )
                    ax_linescan.set_xlim([max(cell_z_lim), min(cell_z_lim)])  # inverse z axis
                    if xrf_waxs_col in linescan_broken_axes:
                        ax_linescan_zoomed.set_ylim([-0.1, linescan_broken_y])
                        ax_linescan.set_ylim([linescan_broken_y, ax_linescan.get_ylim()[1]])
                    elif linescan_ylim is not None:
                        ax_linescan.set_ylim([-0.1, linescan_ylim])
                    # tools.get_lim_with_margin(
                    #    lim=[row_h5_data_columns.cmap_min, row_h5_data_columns.cmap_max],
                    #    margin=0.1))

            # dashed line of event start -after id_Scan for correct ylim
            if id_scan_type == 'env_change':
                tchange = df_linescan_data_scan.t_abs__min.iloc[0],
                for ax in axs_env:
                    ylim = ax.get_ylim()

                    ax.vlines(
                        tchange,
                        *ylim,
                        'black',
                        '--',
                    )
                    ax.set_ylim(ylim)
                if title_base is None:
                    title_base = f'id_scan_env_change'
                title_base += f'_{id_scans_selected[0]}'
            elif id_scan_type == 'map':
                title_base = f'map_stability_id_scan_{id_scans_selected[0]}'
            if any([id_scan in analysis_parameters.df_meshes_style.loc[id_sample].index.values for id_scan in id_scans_selected]):
                #for id_scan_map in [id_scan for id_scan in id_scans_selected if id_scan in analysis_parameters.df_meshes_style.loc[id_sample].index.values]:
                id_scan_maps=[id_scan for id_scan in id_scans_selected if id_scan in analysis_parameters.df_meshes_style.loc[id_sample].index.values]
                #id_scan_maps = id_scans_selected[0]
                plot_meshes_selected_time(
                    self.df_scans.loc[lambda df: (
                        (df.index.get_level_values('id_sample')==id_sample)
                        &(df.index.get_level_values('id_scan').isin(id_scan_maps))
                    )].copy(), #[(id_sample, id_scan_map)],],
                    ax=axs_env[-1],  # ax_id_scan,
                    axs_inside=axs_env,
                    position='below',
                )

        #print(axs_waxs_xrf)
        for n_lcp, axs_lcp in axs_waxs_xrf.items():
            last_xrf_waxs_col = len(xrf_waxs_cols) - 1
            #print(n_lcp, axs_lcp, last_xrf_waxs_col)
            ax_cell_z_outer = axs_lcp[last_xrf_waxs_col][0] if axs_lcp[last_xrf_waxs_col][1] is None else axs_lcp[last_xrf_waxs_col][1]

            ax_components, n_plot_label = gs_plot_label_component_outer(
                self,
                id_sample=id_sample,
                fig=fig,
                gs=gs_waxs_xrf[-1, n_lcp],
                ax_parent=ax_cell_z_outer,
                plot_label_x_offset=None,
                plot_label_y_offset=None,
                draw_ticks=False,
                ax_parent_right=True,
                axis='x',
            )
        legend_kwargs = dict(loc='upper left', bbox_to_anchor=(0, -.3))  # -0.3
        print()
        handler_map_list = [item[2] for item in id_scan_legend_entries]
        handler_map = {k: v for dd in handler_map_list for k, v in dd.items()}  # combine to one dict
        if ax_id_scan_cmap_legend_handles:
            ax_id_scan.legend(
                handles=[item[0] for item in id_scan_legend_entries],
                labels=[item[1] for item in id_scan_legend_entries],  # ["measurements"],
                handler_map=handler_map,
                **legend_kwargs
                )
        else:
            ax_id_scan.legend(**legend_kwargs)
        fig.align_ylabels(axs_env)
        fig.align_ylabels([ax_waxs_xrf_all] + [axs_waxs_xrf[0][0][0]])
        fig.align_xlabels([ax_waxs_xrf_all, ax_components])#ax_linescan])  # ax is last graph

        if title_base is None:
            title_base = f'id_scans_{"_".join([str(id_scans_selected[0]) for id_scans_selected in id_scans if len(id_scans_selected) > 0])}'

        export_and_set_title(
            # title=f'{id_sample}_linescan_comparison_id_scans_{"_".join([str(id_scan_change) for id_scan_change in id_scan_changes])}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_{title_add}',
            title=f'{id_sample}_linescan_comparison_{title_base}_lcp_{"_".join([str(pos) for pos in land_channel_positions])}_{title_add}',
            fig=fig,
            set_title=set_title,
            export_plot=export_plot and not interactive_raw_data,
            export_format=['svg', 'png'],
            export_folder=export_folder,
            fig_number=fig_number,
        )
        plt.show()

    return df_linescan_data


