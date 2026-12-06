"""Orthographic central sections of a scalar wave, composited in camera order."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from PIL import Image
from scipy.ndimage import map_coordinates

OUT = Path('figures')
OUT.mkdir(exist_ok=True)
N = 81
RIGHT = np.array([.78,.625,0.])
RIGHT /= np.linalg.norm(RIGHT)
EYE = np.array([RIGHT[1]*.92,-RIGHT[0]*.92,np.sqrt(1-.92**2)])
UP = np.cross(EYE,RIGHT)
ramp = LinearSegmentedColormap.from_list('magnitude', [
    '#111dc3', '#0068ef', '#00c8fc', '#00eabe', '#42ed37',
    '#b6f225', '#ffdb19', '#ff8211', '#ee1607'])
CMAP = ListedColormap(ramp(np.linspace(0, 1, 18)))
LIMIT = .12
NORM = Normalize(0,LIMIT,clip=True)

def field(mode, step):
    return np.fromfile(f'output/{mode}-{step:03}.bin',np.float32).reshape((N,)*3)

def project(points):
    return np.asarray(points) @ np.stack([RIGHT,UP]).T

def raster(u, size):
    axis = np.linspace(-1.62,1.62,size)
    xx,yy = np.meshgrid(axis,axis[::-1])
    base = xx[...,None]*RIGHT+yy[...,None]*UP
    depths, masks, values = [], [], []
    for i in range(3):
        depth = -base[...,i]/EYE[i]
        xyz = base+depth[...,None]*EYE
        masks.append((np.abs(xyz)<=1.000001).all(axis=2))
        coords = (xyz[...,::-1]+1)*(N-1)/2
        val = map_coordinates(u,np.moveaxis(coords,-1,0),order=1,mode='nearest')
        values.append(np.abs(val))
        depths.append(depth)
    order = np.argsort(depths,axis=0)
    values = np.take_along_axis(np.stack(values),order,axis=0)
    masks = np.take_along_axis(np.stack(masks),order,axis=0)
    rgb = np.ones((*xx.shape,3))
    for value,mask in zip(values,masks):
        alpha = .73*mask[...,None]
        rgb = rgb*(1-alpha)+CMAP(NORM(value))[...,:3]*alpha
    return rgb

def sections(ax,u,step,subtitle=None,size=520):
    ax.imshow(raster(u,size),extent=(-1.62,1.62,-1.62,1.62),interpolation='bilinear')
    corner=np.array([-1.,-1.,-1.])
    for dim,label,offset in [(0,'x',(.015,-.072)),(1,'y',(.035,-.07)),(2,'z',(-.09,0))]:
        start=corner.copy()
        if dim==1:start[0]=1
        end=start.copy();end[dim]=1
        line=project([start,end]);ax.plot(*line.T,color='#35383a',lw=.65)
        for t in [-1,-.5,0,.5,1]:
            if t==-1 and dim in (1,2):continue
            p=start.copy();p[dim]=t
            x,y=project(p);ox,oy=offset
            ax.plot([x,x+.32*ox],[y,y+.32*oy],color='.25',lw=.55)
            ax.text(x+ox,y+oy,f'{t:g}',fontsize=8,ha='right' if dim==2 else 'center',va='center')
        x,y=line.mean(axis=0);ox,oy=offset
        ax.text(x+3*ox,y+3*oy,f'${label}$',fontsize=12,ha='center',va='center')
    ax.set(xlim=(-1.69,1.61),ylim=(-1.73,1.53),aspect='equal')
    ax.axis('off')
    ax.set_title(subtitle or f'Step {step}     $t = {step*.01:.2f}$',fontsize=13,pad=2)

def key(fig):
    plate = fig.add_axes([.17, .025, .66, .080], facecolor='white')
    for spine in plate.spines.values():
        spine.set_visible(False)
    plate.set(xticks=[], yticks=[], xlim=(0, 1), ylim=(0, 1))
    steps = np.arange(CMAP.N)[None, :]
    plate.imshow(steps, cmap=CMAP, origin='lower', interpolation='nearest',
                 aspect='auto', extent=(.035, .965, .55, .84), vmin=0, vmax=CMAP.N-1)
    for x, label, align in [(.035, '0.00', 'left'), (.5, '|u|  [model units]', 'center'),
                             (.965, f'{LIMIT:.2f}', 'right')]:
        plate.text(x, .26, label, color='#202020', fontsize=8, va='center', ha=align)


def mesh(u,step):
    x=np.linspace(-1,1,N)
    xx,yy=np.meshgrid(x,x)
    z=u[N//2]
    fig=plt.figure(figsize=(7,5.7))
    ax=fig.add_subplot(projection='3d',proj_type='ortho')
    surf=ax.plot_surface(xx,yy,z,cmap='RdBu_r',vmin=-LIMIT,vmax=LIMIT,
                        rstride=2,cstride=2,linewidth=.28,edgecolor='#303940',antialiased=True)
    ax.view_init(26,-62)
    ax.set(xlabel='$x$',ylabel='$y$',zlabel='$u$',title=f'Central slice, $z=0$     $t={step*.01:.2f}$')
    ax.set_box_aspect((1,1,.55));ax.set_zlim(-.14,.14)
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.set_pane_color((1,1,1,0))
        axis._axinfo['grid'].update(color=(.5,.5,.5,.3),linewidth=.4)
    cb=fig.colorbar(surf,ax=ax,shrink=.5,pad=.06,extend='both')
    cb.set_label('Signed displacement $u$')
    fig.savefig(OUT/'signed-surface.png',dpi=210,bbox_inches='tight')
    plt.close(fig)

if __name__=='__main__':
    step=80;u=field('fixed',step)
    plt.rcParams.update({'font.size':10,'axes.linewidth':.65,'font.family':'DejaVu Sans'})
    fig,ax=plt.subplots(figsize=(6.6,6.4))
    fig.subplots_adjust(left=.05,right=.96,bottom=.14,top=.92)
    sections(ax,u,step,size=960);key(fig)
    fig.savefig(OUT/'wave-sections.png',dpi=210);plt.close(fig)
    mesh(u,step)
    frames = []
    for step in range(0, 301, 10):
        fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.65), dpi=110)
        fig.subplots_adjust(left=.025, right=.975, bottom=.17, top=.84, wspace=.06)
        fig.suptitle(f'Step {step}     $t={step*.01:.2f}$', y=.98, fontsize=12)
        for ax, mode, label in zip(axes, ('fixed', 'sponge'), ('Fixed wall', 'Absorbing layer')):
            sections(ax, field(mode, step), step, label, size=360)
        key(fig)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
        plt.close(fig)
    frames[0].save(OUT / 'boundary-comparison.gif', save_all=True, append_images=frames[1:],
                   duration=[150]*(len(frames)-1)+[650], loop=0, disposal=2)
