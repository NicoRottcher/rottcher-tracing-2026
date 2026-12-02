"""
Scripts for displaying cell models from stp file and calculate beam crosssection of a beam through the components
Created in 2025
@author: Nico Röttcher
"""

import numpy as np
import pandas as pd
from collections import defaultdict
from trimesh.ray.ray_triangle import RayMeshIntersector

import trimesh
import pyrender

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

from rottcher_tracing.config import load_paths
paths=load_paths()

def resolve_filepath(path):
    """
    param path: str or Path
        str: evaluated as relative to package file using paths.path_to_cad_model
        Path: evaluated as absolute path
    """
    if isinstance(path, str):
        return paths.path_to_cad_model / path
    else:
        return path


def get_default_material_color_map(material_color_map=None):
    default_material_color_map = {
        'PEEK': 'peru',
        'Ti': 'grey',
        'Ti_porous': 'slategrey',
        'IrB': '#dfac43',  # 'tab:blue',
        'Ir': '#b27722',  # slightly darker than ACL  #'#dfac43',  # 'tab:blue',
        'Pt': '#0b7d80',  # slightly darker than CCL '#1aa7a9',  #'orange',
        'PTFE': 'wheat',
        'Graphite': 'dimgrey', #'black',
        'C': 'dimgrey', #'black',
        'Nafion': 'green',
        'Water': 'tab:cyan',
        'unknown': 'red',
        'CCL': '#1aa7a9',  # 'orange',
        'ACL': '#dfac43',  # 'blue',
    }
    if material_color_map is None:
        material_color_map = {}
    # Merge user options with defaults
    material_color_map = {**default_material_color_map,
                          **material_color_map  # func input may override default as expected
                          }
    return material_color_map


def get_default_part_material_map(part_material_map=None):
    default_part_material_map = {
        'casing z PEEKu': 'PEEK',
        'Ti-FF_AF_Serp_B4': 'Ti',  # FF_AF_Serp_B4 whyever...
        'Ti-FF_AF_Serp_B4_an': 'Ti',
        'ACL': 'IrB',
        'Bekaert_PTL': 'Ti_porous',
        'CCL': 'Pt',
        'GDL_compressed': 'Graphite',
        'Membrane': 'Nafion',
        'PTFE_8_10_255': 'PTFE',
        'PTFE_8_10_313': 'PTFE',
        'PTFE_8_10_314': 'PTFE',
        'SS-QM2-D-2PM-SwagelokCompany-3D-04-03-2025': 'Steel',
    }
    if part_material_map is None:
        part_material_map = {}
    # Merge user options with defaults
    part_material_map = {**default_part_material_map,
                         **part_material_map  # func input may override default as expected
                         }
    return part_material_map


def load_meshes(
        stp_file=paths.path_to_cad_model_file_stp, #"20250503_inner_cell_Assembly.stp",
        exclude_meshes=None,
        render_scene=True,
        print_mesh_names=True,
):
    if exclude_meshes is None:
        exclude_meshes = ['COMPOUND', 'SS-QM2-D-2PM-SwagelokCompany-3D-04-03-2025', 'geometry_11', 'geometry_12']

    # Load the STEP file (or STL if needed)
    stp_file_trimesh = trimesh.load(stp_file)
    scene_stp_file = trimesh.Scene(stp_file_trimesh)  # global scene
    scene = trimesh.Scene()  # empty scene to add individual parts with correct coordinate system

    # meshes in individual coordiantion system
    for name, mesh in stp_file_trimesh.geometry.items():
        if name in exclude_meshes:
            continue
        print(f'Add part {name}') if print_mesh_names else ''
        # print([scene_stp_file.graph[n] for n in scene_stp_file.graph.nodes_geometry])
        node = [n for n in scene_stp_file.graph.nodes_geometry if scene_stp_file.graph[n][1] == name][0]
        transform, _ = scene_stp_file.graph.get(node)

        # Apply the transform to mesh
        mesh_global = mesh.copy()
        mesh_global.apply_transform(transform)

        scene.add_geometry(mesh_global, node_name=name, geom_name=name)
    if render_scene:
        # Create a coordinate axis mesh (default is length=1)
        axis = trimesh.creation.axis(origin_size=0.01,
                                     # axis_radius=0.001,
                                     )  # origin_size controls sphere at center

        scene.add_geometry(axis, node_name='axes', geom_name='coord_system')
        exclude_meshes += ['coord_system']

        display(scene.show())
    return scene


def _calculate_crossections(
        ny, nz, scene, part_material_map, ray_origins, ray_directions,
        exclude_meshes=None,
        render_cross_sections=False,
        print_not_crossed_info=True
):
    if exclude_meshes is None:
        exclude_meshes = ['COMPOUND', 'SS-QM2-D-2PM-SwagelokCompany-3D-04-03-2025', 'geometry_11', 'geometry_12']

    material_paths = defaultdict(lambda: np.zeros((ny, nz)))

    for name, mesh in scene.geometry.items():
        if name in exclude_meshes:
            continue
        if print_not_crossed_info:
            print(f'Analyze ray through {name}')
        material = part_material_map.get(name, "unknown")

        intersector = RayMeshIntersector(mesh)

        # Get entry/exit points
        locations, index_ray, index_tri = intersector.intersects_location(
            ray_origins=ray_origins / 1000,  # transform mm to m,
            ray_directions=ray_directions,
            multiple_hits=True
        )
        locations = locations * 1000

        # Group by ray: compute path lengths
        hit_by_ray = defaultdict(list)
        for i, ray_idx in enumerate(index_ray):
            # print(ray_idx_y, ray_idx_z)
            hit_by_ray[ray_idx].append(locations[i])
        if len(hit_by_ray) == 0:
            if print_not_crossed_info:
                print('No crossing with ray detected - you might need to increase resolution')

        for ray_idx, hits in hit_by_ray.items():
            if len(hits) >= 2:
                hits = sorted(hits, key=lambda p: p[0])  # sort by X
                path_length = 0
                for i in range(0, len(hits) - 1, 2):
                    segment = np.linalg.norm(hits[i + 1] - hits[i])
                    path_length += segment

                ray_idx_y = ray_idx % nz  # column index in Y direction
                ray_idx_z = ray_idx // nz  # row index in Z direction
                material_paths[material][ray_idx_z, ray_idx_y] += path_length

        if render_cross_sections:
            # visualize whether beam goes through part
            scene2 = pyrender.Scene()
            scene2.add(pyrender.Mesh.from_trimesh(mesh))

            rays_points = ray_origins  # shape (num_rays, 3)
            hit_points = locations  # from intersects_location()

            # Add ray origins as small spheres
            for p in rays_points[::500]:  # sample to avoid overload
                sphere = trimesh.creation.uv_sphere(radius=0.002)
                sphere.apply_translation(p)
                scene2.add(pyrender.Mesh.from_trimesh(sphere, smooth=False))

            # Add intersection points as red spheres
            for p in hit_points[::100]:
                sphere = trimesh.creation.uv_sphere(radius=0.002)
                sphere.apply_translation(p)
                mesh = pyrender.Mesh.from_trimesh(sphere, smooth=False)
                mesh.primitives[0].material = pyrender.MetallicRoughnessMaterial(baseColorFactor=[1, 0, 0, 1])
                scene2.add(mesh)

            pyrender.Viewer(scene2, use_raymond_lighting=True)

            # break
    return material_paths


def calculate_crosssections_map(y_left__mm=-7,
                                y_right__mm=7,
                                z_top__mm=1.5,
                                z_bot__mm=-2,
                                ny=200,
                                nz=400,
                                stp_file=paths.path_to_cad_model_file_stp, #"20250503_inner_cell_Assembly.stp",
                                exclude_meshes=None,
                                part_material_map=None,
                                material_color_map=None,
                                render_scene=True,
                                data_crosssection_file='data_cross_section.npy',
                                render_cross_sections=False,
                                ):
    if exclude_meshes is None:
        exclude_meshes = ['COMPOUND', 'SS-QM2-D-2PM-SwagelokCompany-3D-04-03-2025', 'geometry_11', 'geometry_12']
    data_crosssection_file = paths.path_to_cad_model/data_crosssection_file
    part_material_map = get_default_part_material_map(part_material_map)
    material_color_map = get_default_material_color_map(material_color_map)

    # 1. Calculate beam positions
    # Define grid resolution (in mm, or your model units)
    y_range = np.linspace(y_left__mm, y_right__mm, ny)
    z_range = np.linspace(z_top__mm, z_bot__mm, nz)

    # Create meshgrid of ray origins
    Y, Z = np.meshgrid(y_range, z_range, indexing='ij')
    ray_origins = np.stack([np.full_like(Y, y_left__mm),  # x_origin (one radius out of center
                            Y,  # y_origin
                            Z  # z_origin
                            ], axis=-1).reshape(-1, 3)
    ray_directions = np.tile([1, 0, 0],  # direction of x-ray [1,0,0,] = along x-axis
                             (ray_origins.shape[0], 1))  # All rays go along +X

    # 2. Load step file with all components and align coordinate system of parts to the global
    scene = load_meshes(
        stp_file=stp_file,
        exclude_meshes=exclude_meshes,
        render_scene=render_scene,
    )

    # 3. calculate cross sections and append to material_paths
    material_paths = _calculate_crossections(
        ny, nz, scene, part_material_map, ray_origins, ray_directions,
        exclude_meshes=exclude_meshes,
        render_cross_sections=render_cross_sections,
    )

    # 4. save crossectin data
    save_data_crosssection(material_paths, y_range, z_range, ray_origins, material_color_map,
                           filename=data_crosssection_file)


def calculate_crosssections_single(
        scene,
        y__mm=0,
        z__mm=0,
        x_0=-7,
        exclude_meshes=None,
        part_material_map=None,
        render_cross_sections=False,
        print_not_crossed_info=False,
):
    part_material_map = get_default_part_material_map(part_material_map)

    ray_origins = np.array([[x_0, y__mm, z__mm]])
    ray_directions = np.array([[1, 0, 0]])

    # 3. calculate cross sections and append to material_paths

    material_paths = _calculate_crossections(
        ny=1,
        nz=1,
        scene=scene,
        part_material_map=part_material_map,
        ray_origins=ray_origins,
        ray_directions=ray_directions,
        exclude_meshes=exclude_meshes,
        render_cross_sections=render_cross_sections,
        print_not_crossed_info=print_not_crossed_info
    )

    dict_out = dict()
    for key, value in dict(material_paths).items():
        dict_out[key] = value[0][0]
    return dict_out


def save_data_crosssection(material_paths, y_range, z_range, ray_origins, material_color_map,
                           filename='data_cross_section.npy'):
    data_cross_section = dict(material_paths=dict(material_paths),
                              y_range=y_range,
                              z_range=z_range,
                              ray_origins=ray_origins,
                              material_color_map=material_color_map,
                              )
    np.save(paths.path_to_cad_model/filename, data_cross_section)  # Save dict of np.arrays as *.npy
    print(f'Saved cross section data as {paths.path_to_cad_model/filename}')

def load_data_crosssection(filename='data_cross_section.npy'):
    data_cross_section = np.load(paths.path_to_cad_model/filename, allow_pickle=True)[()]
    return (data_cross_section['material_paths'],
            data_cross_section['y_range'],
            data_cross_section['z_range'],
            data_cross_section['ray_origins'],
            data_cross_section['material_color_map'])


def alpha_colormap(base_color='blue', N=256):
    """
    Create custom colormap: RGB constant, alpha varies from 0 to 1
    """
    base_rgb = mcolors.to_rgb(base_color)
    colors = [(*base_rgb, alpha) for alpha in np.linspace(0, 1, N)]
    return mcolors.ListedColormap(colors)


def plot_part_material_maps(fig=None,
                            gs_select=None,
                            data_crosssection_file='data_cross_section.npy',
                            add_cbars=True,
                            alpha=None,
                            ):
    """
    plot_part_material_maps using data created with calculate_beam_crosssections and saved in data_crosssection_file
    :param fig: matplotlib.pyplot.figure or None
        figure to add the crossection map and colorbars to
        None create own figure ( and run plt.show() you can't add further plots)
    :param gs_select: matplotlib.gridspec.GridSpec or None
        if given a subgridspec will be build for map and colorbars
        None build gridspec on given figure
    :param data_crosssection_file: str
    :param material_color_map: 
    :return: 
    """
    data_crosssection_file = paths.path_to_cad_model/data_crosssection_file
    material_paths, y_range, z_range, ray_origins, material_color_map = load_data_crosssection(
        filename=data_crosssection_file)
    material_color_map = get_default_material_color_map(material_color_map)

    n_materials = len(material_paths)

    if fig is None:
        fig_internal = plt.figure(figsize=(15, 8))
    else:
        fig_internal = fig

    if add_cbars:
        gs_props = dict(nrows=1,
                        ncols=1 + n_materials,
                        width_ratios=[1] + [0.1] * n_materials,
                        wspace=0.5)
    else:
        gs_props = dict(nrows=1,
                        ncols=1,
                        width_ratios=[1], )
    if gs_select is None:
        # Grid spec with space for colorbars
        gs_internal = gridspec.GridSpec(**gs_props)
    else:
        gs_internal = gs_select.subgridspec(**gs_props)
    ax = fig_internal.add_subplot(gs_internal[0])
    background_color = 'white'  # 'lightskyblue'
    ax.set_facecolor(background_color)
    # for ax, (material, data) in zip(axes, material_paths.items()):
    ax_cbars = []
    for n, (material, data) in enumerate(material_paths.items()):

        # Optional: transpose if you want Z vertical, Y horizontal
        data = data.T  # shape now (nz, ny)

        # Create labeled DataFrame with physical coordinates
        df = pd.DataFrame(data, index=z_range, columns=y_range)

        if material in material_color_map.keys():
            cmap = alpha_colormap(material_color_map[material])
        else:
            cmap = 'viridis'

        # Plot using seaborn
        # sns.heatmap(df,
        #            cmap=cmap,#"viridis", 
        #            cbar=False,
        #            #cbar_kws={"label": "Path length (mm)"}, 
        #            ax=ax)
        im = ax.imshow(
            data,
            extent=[y_range.min(), y_range.max(), z_range.min(), z_range.max()],
            # [y_range[0], y_range[-1], z_range[0], z_range[-1]],#[y_range[0], y_range[-1], z_range[-1], z_range[0], ],
            origin='upper',  # lower, first row is the upper row in the map
            aspect='auto',
            cmap=cmap,
            alpha=alpha,
        )

        ax.set_xlabel('$y$ / mm')
        ax.set_ylabel('$z$ / mm')

        # Colorbar
        if add_cbars:
            ax_cbar = fig_internal.add_subplot(gs_internal[n + 1])
            # Create ScalarMappables for colorbars
            sm = ScalarMappable(cmap=cmap, norm=Normalize(vmin=data.min(), vmax=data.max()))
            fig_internal.colorbar(sm, cax=ax_cbar, alpha=alpha, )
            ax_cbar.set_facecolor(background_color)
            ax_cbar.set_title(f'{material}')
            if n + 1 == len(material_paths):
                ax_cbar.set_ylabel("crossed path / mm")
            ax_cbars += [ax_cbar]
    ax.plot([0], [0], marker='x', color='orange', label='origin', linestyle='')
    # plt.tight_layout()
    if fig is None:
        plt.show()

    if add_cbars:
        return (ax, ax_cbars)
    else:
        return ax


def get_main_material_color(cell_y__mm,
                            cell_z__mm,
                            scene=None,
                            material_color_map=None,
                            **kwargs_loadmeshes):
    """
    Use as DataFrame function:
    self.df_positions.apply(
        lambda row: cell_beam_crossing.get_main_material_color(
            cell_y__mm=row.cell_y__mm,
            cell_z__mm=row.cell_z__mm,
            scene=scene,
            material_color_map=material_color_map,
            ),
        axis=1)
    """

    if scene is None:
        scene = load_meshes(**kwargs_loadmeshes)  # print_mesh_names=False)
    if material_color_map is None:
        material_color_map = get_default_material_color_map()
    if np.isnan(cell_y__mm):
        raise ValueError('cell_y__mm cant be NaN')
    if np.isnan(cell_z__mm):
        raise ValueError('cell_z__mm cant be NaN')
    materials_paths = calculate_crosssections_single(
        scene=scene,
        y__mm=cell_y__mm,
        z__mm=cell_z__mm,
    )
    if len(materials_paths) == 0:
        print(f'No hit with cell at y={cell_y__mm}, z={cell_z__mm}, return tab:red')
        return 'tab:red'
    main_material = [key for key, value in materials_paths.items() if value == max(materials_paths.values())][0]
    return material_color_map[main_material]


def get_main_material(cell_y__mm,
                            cell_z__mm,
                            scene=None,
                            **kwargs_loadmeshes):
    """
    Use as DataFrame function:
    self.df_positions.apply(
        lambda row: cell_beam_crossing.get_main_material_color(
            cell_y__mm=row.cell_y__mm,
            cell_z__mm=row.cell_z__mm,
            scene=scene,
            material_color_map=material_color_map,
            ),
        axis=1)
    """

    if scene is None:
        scene = load_meshes(**kwargs_loadmeshes)  # print_mesh_names=False)
    if np.isnan(cell_y__mm):
        raise ValueError('cell_y__mm cant be NaN')
    if np.isnan(cell_z__mm):
        raise ValueError('cell_z__mm cant be NaN')
    materials_paths = calculate_crosssections_single(
        scene=scene,
        y__mm=cell_y__mm,
        z__mm=cell_z__mm,
    )
    if len(materials_paths) == 0:
        print(f'No hit with cell at y={cell_y__mm}, z={cell_z__mm}, return tab:red')
        return 'tab:red'
    main_material = [key for key, value in materials_paths.items() if value == max(materials_paths.values())][0]
    return main_material