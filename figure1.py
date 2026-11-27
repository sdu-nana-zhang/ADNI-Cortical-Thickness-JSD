import argparse
from ctypes import CDLL, c_float, c_int, c_void_p
from pathlib import Path
import sys

import matplotlib
import nibabel.freesurfer.io as fs
import numpy as np
from PIL import Image
from scipy.special import ndtr

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import ConnectionPatch, Rectangle


INK = '#F1F5F9'
WIRE = '#CBD7E1'
GRAY = '#555C64'
REGION = b'middletemporal'
PATCH_MM = (6.8, 4.5)
BACKGROUND = '#FFFFFF'
TEXT = '#202E3A'
MUTED = '#4E6271'
GROUPS = ('CN', 'AD')
GROUP_LABELS = ('Cognitively normal', 'Clinical Alzheimer’s disease')
CMAP = LinearSegmentedColormap.from_list('Blue to yellow', list(zip(
    [0, .18, .36, .53, .68, .83, 1],
    ['#0C275D', '#154BA2', '#2189C2', '#37B5C2', '#8EC76D', '#E1D348', '#FFE68C'],
)))
PALETTE = np.rint(CMAP(np.linspace(0, 1, 8192))[:, :3] * 255).astype(np.uint8)
ANGLE = 25.0
LIMITS = (1., 5.)
GRID = np.linspace(0, 6, 1201)
WIDTH = 7.0
DPI = 600


def ptr(array):
    return c_void_p(array.ctypes.data)


def rgb(color):
    return np.rint(np.array(to_rgb(color))*255).astype(np.uint8)


def read_scan(path):
    files = [path / relative_path for relative_path in (
        "surf/lh.white",
        "surf/lh.thickness",
        "label/lh.cortex.label",
        "label/lh.aparc.DKTatlas.annot",
    )]
    v, f = fs.read_geometry(files[0])
    t = fs.read_morph_data(files[1]).astype(np.float32)
    indices = fs.read_label(files[2])
    labels, _, names = fs.read_annot(files[3])
    if len(v) != len(t) or len(v) != len(labels) or f.min() < 0 or f.max() >= len(v):
        raise ValueError('Surface, thickness, and annotation dimensions do not agree')
    if not np.isfinite(v).all() or len(indices) == 0 or indices.min() < 0 or indices.max() >= len(v):
        raise ValueError('Invalid cortex indices or vertex coordinates')
    cortex = np.zeros(len(v), dtype=bool)
    cortex[indices] = True
    dkt = (labels >= 0) & ~np.isin(labels, [i for i,n in enumerate(names) if n.lower() in (b'unknown', b'corpuscallosum', b'medialwall')])
    finite_positive = np.isfinite(t) & (t > 0)
    tri = v[f]
    normal = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])
    area_face = np.linalg.norm(normal, axis=1) / 2
    area = np.bincount(f.ravel(), np.repeat(area_face/3, 3), minlength=len(v))
    valid = cortex & dkt & finite_positive & (area > 0)
    if not valid.any() or (area_face == 0).mean() > .001 or REGION not in names:
        raise ValueError('The reconstructed mesh or target annotations did not pass geometry checks')
    normals = np.column_stack([np.bincount(f.ravel(), np.repeat(normal[:,k], 3), minlength=len(v)) for k in range(3)])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-12)
    roi = labels == names.index(REGION)
    if not (valid & roi).any():
        raise ValueError("No valid thickness measurements in the left middle temporal cortex")
    return dict(v=v, f=np.ascontiguousarray(f, dtype=np.int32), t=t, normals=normals,
                area=area, valid=valid, roi=roi)


def camera(altitude):
    angle = np.deg2rad(altitude)
    return np.array([[-0., -1., 0.], [np.sin(angle), 0., np.cos(angle)],
                     [-np.cos(angle), 0., np.sin(angle)]])


def render(draw, mesh, coords, lighting, rect, size, limits, opacity, width, palette, background, sampling=2):
    sx, sy, span_w, span_h = rect
    image_w,image_h = [round(k*sampling) for k in size]
    pixels = np.asarray(coords, dtype=np.float32).copy()
    pixels[:,0] = (coords[:,0] - sx + span_w/2) * image_w/span_w
    pixels[:,1] = (sy - coords[:,1] + span_h/2) * image_h/span_h
    im = np.empty((image_h,image_w,3), dtype=np.uint8)
    im[:] = rgb(background)
    owner = np.full((image_h,image_w), -1, dtype=np.int32)
    validity = mesh['valid'].astype(np.uint8)
    wire_rgb, gray_rgb = rgb(WIRE), rgb(GRAY)
    draw(ptr(pixels),ptr(mesh['t']),ptr(lighting),ptr(validity),ptr(mesh['f']),len(mesh['f']),
         ptr(palette),len(palette),*limits,image_w,image_h,opacity,width*sampling,
         ptr(im),ptr(owner),ptr(wire_rgb),ptr(gray_rgb))
    im = Image.fromarray(im).resize(tuple(size), Image.Resampling.LANCZOS) if sampling > 1 else Image.fromarray(im)
    return im, owner


def pick_patch(draw, mesh, coords, lighting, initial, limits, palette):
    _, owner = render(draw,mesh,coords,lighting,initial,(1280,921),limits,.0,0,palette,'#FFFFFF',1)
    hits = np.bincount(owner.ravel()+1,minlength=len(mesh['f'])+1)[1:]
    f = mesh['f']
    member = (mesh['roi'] & mesh['valid'])[f].all(axis=1)
    visible = np.flatnonzero(member & (hits>=12))
    if not len(visible):
        raise ValueError('No unobscured triangle in left middle temporal ROI')
    centroids = coords[f[visible]].mean(axis=1)
    target = np.median(centroids[:,:2],axis=0)
    candidate = visible[np.argsort(np.linalg.norm(centroids[:,:2]-target,axis=1),kind='stable')]
    for fi in candidate[:48]:
        x,y = coords[f[fi]].mean(axis=0)[:2]
        patch_rect = (x,y,*PATCH_MM)
        _, own = render(draw,mesh,coords,lighting,patch_rect,(600,397),limits,0,0,palette,'#FFFFFF',1)
        inter = np.unique(own[own>=0])
        face_area_pixels = np.count_nonzero(own==fi)
        if 30 <= len(inter) <= 330 and face_area_pixels >= 240 and (own>=0).mean() > .98:
            return patch_rect, int(fi)
    raise ValueError('No clearly readable local patch at the common magnification')


def annotate_triangle(ax, mesh, coords, rect, index):
    vv = mesh['f'][index]
    x = (coords[vv,0]-rect[0]+rect[2]/2)/rect[2]
    y = (coords[vv,1]-rect[1]+rect[3]/2)/rect[3]
    order = np.argsort(x)
    for j,pos in zip(order,[(.07,.80),(.52,.13),(.94,.80)]):
        ax.scatter(x[j],y[j],s=8,facecolor=INK,edgecolor='#141C25',linewidth=.35,transform=ax.transAxes,zorder=6)
        ax.annotate(f'{mesh["t"][vv[j]]:.2f} mm',xy=(x[j],y[j]),xytext=pos,xycoords='axes fraction',
                    fontsize=7.1,ha='right' if pos[0]>.9 else 'left' if pos[0]<.2 else 'center',va='center',color=INK,
                    bbox={'boxstyle':'round,pad=.22','fc':'#111723','ec':'none','alpha':.96},
                    arrowprops={'arrowstyle':'-','lw':.55,'color':INK,'shrinkA':2,'shrinkB':2},zorder=8)


def binned_kde(t, areas):
    h = .1
    spacing = h / 32
    weight = areas / areas.sum()
    location = t.astype(float) / spacing
    left = np.floor(location).astype(int)
    frac = location - left
    n_centers = left.max() + 2
    binned_weight = np.bincount(left, weight * (1 - frac), minlength=n_centers)
    binned_weight += np.bincount(left + 1, weight * frac, minlength=n_centers)
    centers = np.flatnonzero(binned_weight) * spacing
    w = binned_weight[binned_weight > 0]
    u = (GRID[:, None] - centers) / h
    v = (GRID[:, None] + centers) / h
    density = (np.exp(-u * u / 2) + np.exp(-v * v / 2)) @ w / (h * np.sqrt(2 * np.pi))
    breaks = np.r_[np.linspace(0, 6, 257), np.inf]
    p = np.zeros(len(breaks) - 1)
    for c in (centers, -centers):
        a = (breaks[:-1, None] - c) / h
        b = (breaks[1:, None] - c) / h
        p += np.where(a > 0, ndtr(-a) - ndtr(-b), ndtr(b) - ndtr(a)) @ w
    if not np.isclose(p.sum(), 1, atol=1e-12) or np.any(p < 0):
        raise ValueError('Invalid reflected KDE mass')
    return density, p / p.sum()


def projected(mesh):
    basis=camera(ANGLE)
    coordinates=mesh['v']@basis.T
    light_dir=.86*basis[2]+.40*basis[1]-.22*basis[0]
    light_dir /= np.linalg.norm(light_dir)
    shade=.77+.23*np.maximum(mesh['normals']@light_dir,0)
    return coordinates,np.ascontiguousarray(shade,dtype=np.float32)


def positions(projs):
    span=np.array([np.ptp(x[0][:,:2],axis=0) for x in projs]).max(axis=0)
    ratio=3.18/2.30
    width_mm=max(1.025*span[0],1.04*span[1]*ratio)
    return [(*((p[0][:,:2].max(axis=0)+p[0][:,:2].min(axis=0))/2),width_mm,width_mm/ratio) for p in projs]


def plot_density(ax, density):
    for g,y,c,ls in zip(GROUPS,density,('#166B94', '#B4541F'),('-','--')):
        ax.plot(GRID,y,color=c,linewidth=1.45,label=g,linestyle=ls)
    ax.set_xlim(0,6)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Cortical thickness (mm)',color=TEXT,fontsize=8.0,labelpad=1)
    ax.set_ylabel('Density (mm⁻¹)',color=TEXT,fontsize=8.0)
    ax.tick_params(labelsize=7.0,colors=MUTED,length=2.4,pad=2)
    for side in ['top','right']:
        ax.spines[side].set_visible(False)
    for side in ['bottom','left']:
        ax.spines[side].set_color(MUTED)
        ax.spines[side].set_linewidth(.55)
    ax.set_facecolor(BACKGROUND)
    ax.legend(loc='upper right',frameon=False,labelcolor=TEXT,fontsize=8.0,ncol=2,handletextpad=.4,columnspacing=.9)


def panel_mark(fig, whole, inset, full, zoom, color):
    x = (zoom[0]-full[0])/full[2]+.5
    y = (zoom[1]-full[1])/full[3]+.5
    w,h=zoom[2]/full[2],zoom[3]/full[3]
    whole.add_patch(Rectangle((x-w/2,y-h/2),w,h,transform=whole.transAxes,
                                  linewidth=.9,edgecolor='#FFFFFF',facecolor='none',zorder=4))
    fig.add_artist(ConnectionPatch((x,y-h/2),(.50,1),coordsA=whole.transAxes,coordsB=inset.transAxes,
                                       color=color,linewidth=.48,zorder=5))


def plot(draw, meshes, projections, rects, patches, density, out):
    top = 1.78
    height = 4.27 + top
    fig = plt.figure(figsize=(WIDTH, height), facecolor=BACKGROUND)
    for i, group_label in enumerate(GROUP_LABELS):
        x = .18 + 3.45 * i
        fig.text(x / WIDTH, (4.095 + top) / height, f'{"AB"[i]}    {group_label}',
                 fontsize=10.1, fontweight='bold', color=TEXT, ha='left', va='center')
        whole = fig.add_axes([x / WIDTH, (1.58 + top) / height, 3.18 / WIDTH, 2.30 / height], zorder=3)
        im, _ = render(draw, meshes[i], *projections[i], rects[i],
                       (round(3.18 * DPI), round(2.30 * DPI)), LIMITS,
                       .72, 1.05 * DPI / 600, PALETTE, BACKGROUND, sampling=2)
        whole.imshow(im, aspect='auto', interpolation='none')
        whole.set_axis_off()
        inset_width = 1.77
        inset_height = inset_width * PATCH_MM[1] / PATCH_MM[0]
        inset = fig.add_axes([(x + (3.18 - inset_width) / 2) / WIDTH, (.48 + top) / height,
                              inset_width / WIDTH, inset_height / height], zorder=4)
        zoom, face_idx = patches[i]
        detail, _ = render(draw, meshes[i], *projections[i], zoom,
                           (round(inset_width * DPI), round(inset_height * DPI)), LIMITS,
                           .81, 1.28 * DPI / 600, PALETTE, BACKGROUND, sampling=2)
        inset.imshow(detail, aspect='auto', interpolation='none')
        inset.set_xticks([])
        inset.set_yticks([])
        for spine in inset.spines.values():
            spine.set_color(MUTED)
            spine.set_linewidth(.45)
        panel_mark(fig, whole, inset, rects[i], zoom, MUTED)
        annotate_triangle(inset, meshes[i], projections[i][0], zoom, face_idx)
    fig.text(.5, (.421 + top) / height, 'Left middle temporal cortex',
             fontsize=7.65, ha='center', va='center', color=MUTED)
    cax = fig.add_axes([.342, (.275 + top) / height, .316, .064 / height])
    cbar = fig.colorbar(
        plt.cm.ScalarMappable(norm=Normalize(*LIMITS), cmap=CMAP),
        cax=cax, orientation='horizontal', ticks=[1, 2, 3, 4, 5],
    )
    cbar.outline.set_edgecolor(MUTED)
    cbar.outline.set_linewidth(.55)
    cbar.ax.tick_params(labelsize=7.1, colors=TEXT, length=2, pad=1.3)
    cbar.set_label('Cortical thickness (mm)', color=TEXT, fontsize=8.1, labelpad=1.25)
    fig.text(.968, (.16 + top) / height, 'Gray: excluded vertices',
             fontsize=7.25, ha='right', color=MUTED)
    fig.text(.18 / WIDTH, 1.63 / height,
             'C    Area-weighted thickness distributions in the left middle temporal cortex',
             fontsize=9.0, fontweight='bold', color=TEXT, va='center')
    plot_density(fig.add_axes([.19, .35 / height, .62, 1.01 / height]), density)
    save(fig, out)


def save(fig, out):
    png = out / "Figure1.png"
    fig.savefig(png, dpi=DPI)
    fig.savefig(out / "Figure1.pdf", dpi=DPI)
    with Image.open(png) as image:
        image.convert("RGB").save(
            out / "Figure1.tiff", dpi=(DPI, DPI), compression="tiff_lzw"
        )
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Render the ADNI cortical thickness figure.")
    parser.add_argument("--cn", required=True, type=Path, help="FastSurfer reconstruction for the CN scan")
    parser.add_argument("--ad", required=True, type=Path, help="FastSurfer reconstruction for the AD scan")
    parser.add_argument("--out", required=True, type=Path, help="Output directory")
    extension = {"win32": ".dll", "darwin": ".dylib"}.get(sys.platform, ".so")
    parser.add_argument(
        "--renderer", "--dll", type=Path,
        default=Path(__file__).with_name(f"rasterize{extension}"),
    )
    args = parser.parse_args()

    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42})
    draw = CDLL(str(args.renderer.resolve())).draw
    draw.argtypes = [
        c_void_p, c_void_p, c_void_p, c_void_p, c_void_p,
        c_int, c_void_p, c_int, c_float, c_float, c_int, c_int, c_float, c_float,
        c_void_p, c_void_p, c_void_p, c_void_p,
    ]
    draw.restype = None

    meshes = [read_scan(path) for path in (args.cn, args.ad)]
    density = []
    for mesh in meshes:
        temporal = mesh["valid"] & mesh["roi"]
        curve, _ = binned_kde(mesh["t"][temporal], mesh["area"][temporal])
        density.append(curve)
    projections = [projected(mesh) for mesh in meshes]
    rects = positions(projections)
    patches = [
        pick_patch(draw, mesh, *projection, rect, LIMITS, PALETTE)
        for mesh, projection, rect in zip(meshes, projections, rects)
    ]
    args.out.mkdir(parents=True, exist_ok=True)
    plot(draw, meshes, projections, rects, patches, density, args.out)


if __name__ == "__main__":
    main()
