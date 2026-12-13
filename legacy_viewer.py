import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from fault_builder import chinese_font
chinese_font()
from matplotlib.widgets import Slider, Button
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree

# All coordinates in km; same profiles and rotation centre as build_mesh.py.
MAIN_X = [0, 1, 2.5, 4.5, 7, 10]
MAIN_Z = [-2.2, -3.5, -4.8, -5.8, -6.5, -7]
SUB_X = [-5, -4, -2.5, -1, 1, 3]
SUB_Z = [-4.2, -5, -5.7, -6.2, -6.6, -6.8]
CENTRE = np.array([-1., 0., -5.5])

def surface(xc, zc, length):
    # Match the 20 planar strips of the original Gmsh model.
    xs = np.linspace(xc[0], xc[-1], 21)
    zs = PchipInterpolator(xc, zc)(xs)
    x = np.linspace(xs[0], xs[-1], 161)
    y = np.linspace(-length/2, length/2, 201)
    X, Y = np.meshgrid(x, y)
    return np.stack([X, Y, np.interp(X, xs, zs)], axis=-1)

def transform(p, dx, dy, dz, strike, dip):
    a, b = np.deg2rad([strike, dip])
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    return (p-CENTRE) @ (Rz @ Ry).T + CENTRE + [dx, dy, dz]

MAIN = surface(MAIN_X, MAIN_Z, 20)
main_points = MAIN.reshape(-1, 3)
tree = cKDTree(main_points)
fig = plt.figure(figsize=(12, 8))
fig.canvas.manager.set_window_title('SeisSol | 双断层几何')
ax = fig.add_axes([0.04, 0.36, 0.92, 0.60], projection='3d')
ax.set(xlabel='X (km)', ylabel='Y (km)', zlabel='Z (km)', xlim=(-15,20), ylim=(-20,20), zlim=(-17,0))
ax.set_box_aspect((35,40,17))
ax.view_init(elev=25, azim=-60)
ax.plot_surface(*MAIN.transpose(2,0,1), color='steelblue', alpha=.8, rstride=10,cstride=8,edgecolor='none')
fig.text(.06,.96,'F2 主断层：蓝色 | F1 次级断层：橙色 | 虚线：采样最近点', fontsize=11)
status = fig.text(.06,.32,'',fontsize=10)
labels = [('X 偏移 (km)',-10,10,0,.1),('Y 偏移 (km)',-15,15,0,.1),('Z 偏移 (km)',-5,5,0,.1),('走向 (°)',-90,90,0,1),('倾角旋转 (°)',-30,30,0,1),('F1 长度 (km)',2,20,10,.5)]
sliders=[]
for i,(label,lo,hi,initial,step) in enumerate(labels):
    sliders.append(Slider(fig.add_axes([.24,.275-i*.041,.60,.023]), label,lo,hi,valinit=initial,valstep=step))
artists=[]
current={}

def update(_=None):
    dx,dy,dz,strike,dip,length=[s.val for s in sliders]
    sub=transform(surface(SUB_X,SUB_Z,length),dx,dy,dz,strike,dip)
    pts=sub.reshape(-1,3)
    dist,idx=tree.query(pts)
    j=int(np.argmin(dist)); p=main_points[idx[j]]; q=pts[j]; d=float(dist[j])
    for artist in artists: artist.remove()
    artists.clear()
    artists.append(ax.plot_surface(*sub.transpose(2,0,1),color='darkorange',alpha=.8,rstride=10,cstride=8,edgecolor='none'))
    artists.extend(ax.plot(*np.stack([p,q]).T,'k--',linewidth=2,marker='o',markersize=4))
    outside=bool(np.any(pts < [-15,-20,-17]) or np.any(pts > [20,20,0]))
    warning=(' | 超出计算域' if outside else '') + (' | 可能接触，请检查 CAD' if d<.2 else '')
    status.set_text(f'采样最短距离： {d:.3f} km{warning}')
    current.update(offset_x=float(dx*1000),offset_y=float(dy*1000),offset_z=float(dz*1000),strike_angle=float(strike),dip_angle=float(dip),secondary_length=float(length*1000),sampled_min_distance_m=d*1000,outside_domain=outside)
    fig.canvas.draw_idle()

for s in sliders: s.on_changed(update)
reset=Button(fig.add_axes([.06,.012,.13,.05]),'重置')
save=Button(fig.add_axes([.82,.012,.13,.05]),'保存模型')
def reset_all(_):
    for s in sliders: s.reset()
def save_params(_):
    path=Path(__file__).resolve().with_name('geometry_params.json')
    path.write_text(json.dumps(current,indent=2),encoding='utf-8')
    status.set_text('已保存：'+str(path))
    fig.canvas.draw_idle()
reset.on_clicked(reset_all)
save.on_clicked(save_params)
update()
plt.show()
