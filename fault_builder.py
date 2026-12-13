"""Native desktop fault geometry editor; coordinates in km, exported mesh in m."""
import json, sys, subprocess
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid

BASE = [([0,1,2.5,4.5,7,10],[-2.2,-3.5,-4.8,-5.8,-6.5,-7],20), ([-5,-4,-2.5,-1,1,3],[-4.2,-5,-5.7,-6.2,-6.6,-6.8],10)]

def defaults():
    return [dict(mode='trace', profile=np.column_stack([x,z]).tolist(), x=x[0], y=0., depth=-z[0], length=L, width=11.2 if i==0 else 8.5, upper=55., lower=10., bend=1.4, strike=0., dip=0.) for i,(x,z,L) in enumerate(BASE)]

def profile(f, n=21):
    if f['mode']=='trace':
        p=np.asarray(f['profile'],float)
        if len(p)<2 or np.any(np.diff(p[:,0])<=0): raise ValueError('剖面的 X 坐标必须严格递增。')
        x=np.linspace(p[0,0],p[-1,0],n); z=PchipInterpolator(p[:,0],p[:,1])(x)
        return np.column_stack([x-x[0],z-z[0]])
    s=np.linspace(0,f['width'],max(n,401)); a=np.deg2rad(f['lower']+(f['upper']-f['lower'])*(1-s/f['width'])**f['bend'])
    x=cumulative_trapezoid(np.cos(a),s,initial=0); z=-cumulative_trapezoid(np.sin(a),s,initial=0)
    return np.column_stack([np.interp(np.linspace(0,s[-1],n),s,x),np.interp(np.linspace(0,s[-1],n),s,z)])

def edges(f,n=21):
    p=profile(f,n); a,b=np.deg2rad([f['strike'],f['dip']]); rz=np.array([[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0],[0,0,1]]); ry=np.array([[np.cos(b),0,np.sin(b)],[0,1,0],[-np.sin(b),0,np.cos(b)]])
    return np.array([np.column_stack([p[:,0],np.full(n,y),p[:,1]])@(rz@ry).T+[f['x'],f['y'],-f['depth']] for y in [-f['length']/2,f['length']/2]])

def surface(e,n=101):
    # Interpolate the exact piecewise-planar preview, not a different smooth surface.
    u=np.linspace(0,1,n); v=np.linspace(0,1,n); t=np.linspace(0,1,e.shape[1]); a=np.array([np.interp(u,t,e[0,:,i]) for i in range(3)]).T; b=np.array([np.interp(u,t,e[1,:,i]) for i in range(3)]).T
    return a[None,:,:]*(1-v[:,None,None])+b[None,:,:]*v[:,None,None]

def save_model(path, faults):
    Path(path).write_text(json.dumps({'units':'km','faults':faults,'edges_km':[edges(f).tolist() for f in faults]},indent=2),encoding='utf-8')

def chinese_font():
    from matplotlib import rcParams, font_manager
    import warnings
    names = {f.name for f in font_manager.fontManager.ttflist}
    for name in ('Noto Sans CJK SC', 'Source Han Sans SC', 'Microsoft YaHei', 'SimHei', 'PingFang SC', 'WenQuanYi Zen Hei', 'Noto Sans CJK JP', 'Noto Serif CJK JP'):
        if name in names:
            rcParams['font.family'] = name
            break
    else:
        warnings.warn('未找到中文字体。Ubuntu 可安装 fonts-noto-cjk。')
    rcParams['axes.unicode_minus'] = False

def run_gui():
    chinese_font()
    import tkinter as tk
    from tkinter import ttk,filedialog,messagebox,simpledialog
    from tkinter import font as tkfont
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
    from matplotlib.image import imread
    class ChineseToolbar(NavigationToolbar2Tk):
        toolitems = tuple((name, tip, icon, callback) for name, tip, icon, callback in [
            ('主页','恢复初始视图','home','home'), ('后退','返回上一视图','back','back'), ('前进','进入下一视图','forward','forward'), (None,None,None,None), ('平移','平移视图','move','pan'), ('缩放','框选缩放','zoom_to_rect','zoom'), (None,None,None,None), ('保存','保存图像','filesave','save_figure')])
    root=tk.Tk(); root.title('FaultBuilder 2.0 中文版 | 三维断层建模'); root.geometry('1330x820'); root.minsize(970,650)
    for name in ('TkDefaultFont','TkTextFont','TkMenuFont','TkCaptionFont'):
        fnt=tkfont.nametofont(name); available=set(tkfont.families(root)); family=next((f for f in ('Noto Sans CJK SC','Microsoft YaHei','SimHei','PingFang SC','WenQuanYi Zen Hei','Noto Sans CJK JP') if f in available),None)
        if family: fnt.configure(family=family)
    faults=defaults(); selected=tk.IntVar(value=0); mode=tk.StringVar(value='trace'); status=tk.StringVar(); drawing=False; trace=[]; background=None; pending=None; process=None
    left=ttk.Frame(root,padding=10); left.pack(side='left',fill='y'); right=ttk.Frame(root); right.pack(side='right',fill='both',expand=True)
    ttk.Label(left,text='三维断层建模',font=('TkDefaultFont',16,'bold')).pack(anchor='w'); ttk.Label(left,text='F2 主断层 / F1 次级断层').pack(anchor='w')
    fig=Figure(figsize=(9,7),layout='constrained'); gs=fig.add_gridspec(2,2,width_ratios=[1,1.45]); ax=fig.add_subplot(gs[0,0]); plan=fig.add_subplot(gs[1,0]); view=fig.add_subplot(gs[:,1],projection='3d'); canvas=FigureCanvasTkAgg(fig,master=right); canvas.get_tk_widget().pack(fill='both',expand=True); ChineseToolbar(canvas,right).update()
    vars={}; loading=False
    specs=[('x','顶部 X 坐标 (km)',-20,25),('y','顶部 Y 坐标 (km)',-20,20),('depth','顶部埋深 (km)',.1,15),('length','走向长度 (km)',1,30),('width','倾向宽度 (km)',1,25),('upper','浅部倾角 (°)',1,89),('lower','深部倾角 (°)',1,89),('bend','弯曲指数',.2,5),('strike','走向旋转 (°)',-180,180),('dip','附加倾角旋转 (°)',-30,30)]
    def draw():
        nonlocal pending
        pending=None
        try:
            es=[edges(f) for f in faults]; ss=[surface(e) for e in es]; az,el=view.azim,view.elev; old_limits=(ax.get_xlim(),ax.get_ylim())
            for a in (ax,plan,view): a.clear()
            if background is not None: ax.imshow(background[0],extent=background[1],aspect='auto',alpha=.75)
            for i,(e,s,f) in enumerate(zip(es,ss,faults)):
                color=['#2166ac','#e08214'][i]; label=['F2 主断层','F1 次级断层'][i]; mid=e.mean(axis=0)
                # Profile editor is in local, unrotated coordinates translated to top position.
                p=profile(f)+[f['x'],-f['depth']]; ax.plot(p[:,0],p[:,1],color=color,lw=2.5,label=label)
                plan.plot(*e[0,:,:2].T,color=color,lw=1); plan.plot(*e[1,:,:2].T,color=color,lw=1); plan.plot(*e[:,0,:2].T,color=color,lw=2,label=label); plan.plot(*e[:,-1,:2].T,color=color,lw=1)
                view.plot_surface(*s.transpose(2,0,1),color=color,alpha=.83,rcount=21,ccount=21,linewidth=.15,edgecolor=color); view.text(*mid[len(mid)//2],label,color=color)
            if trace: ax.plot(*np.array(trace).T,'m.-',lw=2)
            a,b=[s.reshape(-1,3) for s in ss]; d,idx=cKDTree(a).query(b); j=int(np.argmin(d)); pair=np.stack([a[idx[j]],b[j]]); view.plot(*pair.T,'k--',marker='o',ms=3)
            allp=np.concatenate([a,b]); lo=allp.min(axis=0); hi=allp.max(axis=0); lo[2]=min(lo[2],-1); hi[2]=max(hi[2],0); pad=np.maximum((hi-lo)*.08,.4)
            view.set(title='三维断层视图',xlabel='X km',ylabel='Y km',zlabel='Z km',xlim=(lo[0]-pad[0],hi[0]+pad[0]),ylim=(lo[1]-pad[1],hi[1]+pad[1]),zlim=(lo[2]-pad[2],hi[2]+pad[2])); view.set_box_aspect(hi-lo+2*pad); view.view_init(el,az)
            ax.set(title='XZ 局部剖面 / 绘制',xlabel='X (km)',ylabel='Z (km)'); plan.set(title='XY 平面视图',xlabel='X (km)',ylabel='Y (km)'); ax.legend(loc='best',fontsize=8); plan.set_aspect('equal',adjustable='datalim'); ax.grid(alpha=.2); plan.grid(alpha=.2)
            if drawing: ax.set_xlim(old_limits[0]); ax.set_ylim(old_limits[1])
            status.set(f'采样最短间距：{d[j]:.3f} km'+(' | 可能接触' if d[j]<.2 else '')+(' | 到达或超出自由地表' if hi[2]>0 or allp[:,2].max()>=0 else '')+(' | 请从左向右点击或拖动绘制' if drawing else ''))
            canvas.draw_idle()
        except Exception as ex: status.set(str(ex))
    def schedule(*_):
        nonlocal pending
        if loading:return
        try:
            f=faults[selected.get()]; f.update({k:float(v.get()) for k,v in vars.items()}); f['mode']=mode.get()
        except (ValueError,tk.TclError):return
        if pending is not None:root.after_cancel(pending)
        pending=root.after(90,draw)
    def load():
        nonlocal loading,drawing,trace
        drawing=False;trace=[];loading=True; f=faults[selected.get()]; mode.set(f['mode'])
        for k,v in vars.items():v.set(f[k])
        loading=False; draw()
    sel=ttk.Frame(left);sel.pack(fill='x',pady=5)
    for i,name in enumerate(['F2 主断层','F1 次级断层']): ttk.Radiobutton(sel,text=name,value=i,variable=selected,command=load).pack(side='left')
    for name,val in [('原始 / 手绘剖面','trace'),('地质参数建模','param')]:ttk.Radiobutton(left,text=name,value=val,variable=mode,command=schedule).pack(anchor='w')
    ttk.Label(left,text='宽度、浅深部倾角及弯曲指数仅在地质参数模式有效',wraplength=290).pack(anchor='w',pady=4)
    for k,label,lo,hi in specs:
        v=tk.DoubleVar();vars[k]=v; row=ttk.Frame(left);row.pack(fill='x');ttk.Label(row,text=label).pack(side='left'); entry=ttk.Entry(row,textvariable=v,width=8);entry.pack(side='right');entry.bind('<Return>',schedule);entry.bind('<FocusOut>',schedule)
        ttk.Scale(left,from_=lo,to=hi,variable=v,command=schedule).pack(fill='x')
    def start():
        nonlocal drawing,trace
        drawing=True;trace=[];draw()
    def point(event):
        if not drawing or event.inaxes!=ax or event.xdata is None or event.ydata is None:return
        if event.button!=1 and 1 not in (getattr(event,'buttons',None) or []):return
        p=[float(event.xdata),float(event.ydata)]
        if not trace or np.linalg.norm(np.subtract(p,trace[-1]))>.03:trace.append(p);draw()
    def apply():
        nonlocal drawing,trace
        if len(trace)<2:messagebox.showerror('剖面绘制','请至少绘制两个点。');return
        p=np.array(trace);p=p[np.argsort(p[:,0])]; keep=np.r_[True,np.diff(p[:,0])>.001];p=p[keep]
        if len(p)<2 or np.any(p[:,1]>=0):messagebox.showerror('剖面绘制','至少需要两个不同的 X 坐标，且 Z 必须小于零。');return
        f=faults[selected.get()];f.update(mode='trace',profile=p.tolist(),x=float(p[0,0]),depth=float(-p[0,1]),strike=0.,dip=0.);drawing=False;trace=[];load()
    def image_load():
        nonlocal background
        path=filedialog.askopenfilename(filetypes=[('图片文件','*.png *.jpg *.jpeg *.webp *.tif'),('所有文件','*')]);
        if not path:return
        ext=simpledialog.askstring('图片比例尺标定','输入左侧 X、右侧 X、底部 Z、顶部 Z（km），以英文逗号分隔：',initialvalue='-10,20,-10,0')
        if not ext:return
        try:
            e=list(map(float,ext.split(',')));assert len(e)==4 and e[0]<e[1] and e[2]<e[3];background=(imread(path),e);draw()
        except Exception as ex:messagebox.showerror('图片',str(ex))
    def clear_image():
        nonlocal background
        background=None;draw()
    def save():
        path=filedialog.asksaveasfilename(defaultextension='.json',initialfile='geometry_params.json');
        if path:
            try:save_model(path,faults);status.set('已保存：'+path)
            except Exception as ex:messagebox.showerror('保存',str(ex))
    def open_model():
        path=filedialog.askopenfilename(filetypes=[('JSON','*.json')]);
        if path:
            try:
                f=json.loads(Path(path).read_text())['faults'];assert len(f)==2;[edges(x) for x in f];faults[:]=f;load()
            except Exception as ex:messagebox.showerror('打开',str(ex))
    def mesh():
        nonlocal process
        if process is not None and process.poll() is None:messagebox.showinfo('网格','已有网格任务正在运行。');return
        path=filedialog.askdirectory(title='选择空的输出文件夹');
        if not path:return
        p=Path(path)
        if any((p/x).exists() for x in ['mesh.msh','double_fault.brep','geometry_params.json','gmsh.log']):messagebox.showerror('网格','请选择新的输出文件夹，避免覆盖已有结果。');return
        h=simpledialog.askfloat('网格','断层目标网格尺寸 (m)',initialvalue=1000,minvalue=50,maxvalue=5000); 
        if h is None:return
        far=simpledialog.askfloat('网格','远场目标网格尺寸 (m)',initialvalue=4000,minvalue=h,maxvalue=20000)
        if far is None:return
        save_model(p/'geometry_params.json',faults)
        with (p/'gmsh.log').open('w') as log:process=subprocess.Popen([sys.executable,str(Path(__file__).with_name('build_mesh.py')),str(p/'geometry_params.json'),'--fault-size',str(h),'--far-size',str(far)],stdout=log,stderr=subprocess.STDOUT,cwd=p)
        status.set('正在生成网格：'+str(p/'gmsh.log'))
        def poll():
            if process.poll() is None:root.after(1000,poll)
            else:messagebox.showinfo('网格',('网格生成完成，拓扑检查通过。' if process.returncode==0 else '网格生成失败，请检查 gmsh.log。')+'\n'+str(p))
        root.after(1000,poll)
    def reset():faults[:]=defaults();load()
    buttons=ttk.Frame(left);buttons.pack(fill='x',pady=6)
    for i,(a,b) in enumerate([('绘制断层',start),('应用剖面',apply),('导入剖面图',image_load),('清除图片',clear_image),('保存模型',save),('打开模型',open_model),('生成网格',mesh),('全部重置',reset)]):ttk.Button(buttons,text=a,command=b).grid(row=i//2,column=i%2,sticky='ew',padx=2,pady=2)
    ttk.Label(right,textvariable=status,wraplength=850).pack(fill='x');canvas.mpl_connect('button_press_event',point);canvas.mpl_connect('motion_notify_event',point);load();root.mainloop()

if __name__=='__main__':
    if '--self-test' in sys.argv:
        f=defaults(); e=edges(f[0]);assert e.shape==(2,21,3); assert np.allclose(e.mean(axis=0)[[0,-1]],[[0,0,-2.2],[10,0,-7]]);f[0]['mode']='param';assert np.all(np.diff(profile(f[0])[:,0])>0); print('几何自检通过')
    else:run_gui()
