import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import __main__
import matplotlib.patches as patches
from pathlib import Path

from lib.Matboard import u

def plot_matboard(
    board,ax,
    color="skyblue",
    edgecolor="navy",
    alpha=0.4,
    show_labels=False,
):
    """
    Visualize each matboard object
    """
    vertices = board.vertices
    axis = {"x": 0, "y": 1, "z": 2}[board.dirc]
    offset = np.zeros(3)
    offset[axis] = board.t.to(u.mm).magnitude / 2
    front = vertices + offset
    back = vertices - offset
    n = len(vertices)
    faces = [front, back[::-1]]
    for i in range(n):
        j = (i + 1) % n
        faces.append([front[i],front[j],back[j],back[i],])
    solid = Poly3DCollection(faces,facecolors=color,edgecolors=edgecolor,linewidths=0.3,alpha=alpha)
    ax.add_collection3d(solid)
    return np.vstack([front, back])


def vis(beam,alpha=0.15,padding=0,show=False):
    """
    Visualize the whole beam in 3D
    """
    fig = plt.figure(figsize=(12, 6))
    ax = fig.add_subplot(111, projection="3d")
    colors = {"x": "#64748B", "y": "#38A3A5", "z": "#E9C46A"}
    all_vertices = []
    #beam.matboards = [beam.matboards[9]]
    for board in beam.matboards:
        vertices = plot_matboard(board,ax,color=colors[board.dirc],alpha=alpha)
        all_vertices.append(vertices)

    vertices = np.vstack(all_vertices)
    mins = vertices.min(axis=0) - padding
    maxs = vertices.max(axis=0) + padding
    ax.view_init(elev=20, azim=-30, vertical_axis="y")
    ax.set_xlim(mins[0], maxs[0])
    ax.set_ylim(mins[1], maxs[1])
    ax.set_zlim(mins[2], maxs[2])
    ax.set_box_aspect(maxs - mins, zoom=1)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set_axis_off()
    # ax.set_xlabel("X (mm)")
    # ax.set_ylabel("Y (mm)")
    # ax.set_zlabel("Z (mm)")
    # plt.tight_layout()
    fig.suptitle(f"3D Model of {Path(__main__.__file__).stem}")
    if show:plt.show()
    else:
        filen = Path(__main__.__file__).resolve()
        output_dir = filen.parent / "result" / filen.stem
        output_dir.mkdir(parents=True, exist_ok=True)
        plt.savefig(output_dir / "visualize.png",dpi=300)
    return ax

def sec(beam,xs=[0],alpha=0.7,show=False):
    """
    Draw the cross section at values in xs
    """
    for x in xs:
        sections = beam._sections_at(x)
        fig, ax = plt.subplots(figsize=(4,5))
        for section in sections:
            polygon = patches.Polygon(section[0][:,2:0:-1], facecolor='skyblue',
                                        edgecolor='blue',
                                        linewidth=0.3,
                                        alpha=alpha,
                                    )
            ax.add_patch(polygon)
        ax.autoscale()
        ax.set_aspect('equal')
        
        fig.suptitle(f"Cross Section of {Path(__main__.__file__).stem} at {x}")
        if show:plt.show()
        else:
            filen = Path(__main__.__file__).resolve()
            output_dir = filen.parent / "result" / filen.stem
            output_dir.mkdir(parents=True, exist_ok=True)
            plt.savefig(output_dir / f"cross_section_at_{x}.png",dpi=300)