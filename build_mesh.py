"""Build embedded tetrahedral mesh from FaultBuilder JSON (km -> m)."""
import argparse,json
from pathlib import Path
from collections import Counter
import numpy as np

def main():
    p=argparse.ArgumentParser();p.add_argument('model',type=Path);p.add_argument('--fault-size',type=float,default=1000);p.add_argument('--far-size',type=float,default=4000);args=p.parse_args()
    import gmsh
    data=json.loads(args.model.read_text()); assert data['units']=='km'; E=np.asarray(data['edges_km'],float)*1000
    if E.shape!=(2,2,21,3) or not np.isfinite(E).all():raise ValueError('无效几何')
    h,H=args.fault_size,args.far_size
    if not 0<h<=H:raise ValueError('无效网格尺寸')
    if E[...,2].max()>=0:raise ValueError('埋藏断层必须位于 Z=0 以下。')
    out=args.model.resolve().parent
    gmsh.initialize()
    try:
        gmsh.model.add('FaultBuilder');occ=gmsh.model.occ
        gmsh.option.setNumber('General.NumThreads',2)
        def make(e):
            a,b=[[occ.addPoint(*xyz,h) for xyz in side] for side in e];cross=[occ.addLine(x,y) for x,y in zip(a,b)];faces=[]
            for i in range(len(a)-1):
                l=occ.addLine(a[i],a[i+1]);r=occ.addLine(b[i],b[i+1]);loop=occ.addCurveLoop([l,cross[i+1],-r,-cross[i]]);faces.append(occ.addPlaneSurface([loop]))
            return faces
        main,sub=map(make,E);occ.synchronize()
        gap=min(occ.getDistance(2,a,2,b)[0] for a in main for b in sub)
        print('CAD 精确最短间距 (m)：',gap,flush=True)
        if not np.isfinite(gap) or gap<=1:raise ValueError('断层接触、相交或距离计算失败。')
        if gap<h:print('警告：间距小于目标网格尺寸，请检查分辨率。',flush=True)
        lo=E.reshape(-1,3).min(axis=0)-10000; hi=E.reshape(-1,3).max(axis=0)+10000;hi[2]=0
        volume=occ.addBox(*lo,*(hi-lo));occ.synchronize();top=[];other=[]
        for dim,tag in gmsh.model.getBoundary([(3,volume)],oriented=False):
            box=gmsh.model.getBoundingBox(dim,tag);(top if abs(box[2])<.001 and abs(box[5])<.001 else other).append(tag)
        if len(top)!=1 or len(other)!=5:raise RuntimeError('计算域边界异常')
        fault=main+sub;gmsh.model.mesh.embed(2,fault,3,volume)
        for dim,tags,tag in [(2,top,101),(2,other,105),(2,fault,103),(3,[volume],1)]:gmsh.model.addPhysicalGroup(dim,tags,tag)
        field=gmsh.model.mesh.field;d=field.add('Distance');field.setNumbers(d,'SurfacesList',fault);t=field.add('Threshold')
        for k,v in [('InField',d),('SizeMin',h),('SizeMax',H),('DistMin',1000),('DistMax',6000)]:field.setNumber(t,k,v)
        field.setAsBackgroundMesh(t)
        gmsh.option.setNumber('Mesh.MeshSizeMin',h);gmsh.option.setNumber('Mesh.MeshSizeMax',H);gmsh.option.setNumber('Mesh.Algorithm3D',1);gmsh.option.setNumber('Mesh.MshFileVersion',2.2);gmsh.option.setNumber('Mesh.ElementOrder',1)
        gmsh.write(str(out/'double_fault.brep'));gmsh.model.mesh.generate(3);gmsh.model.mesh.optimize('')
        # Verify each dynamic rupture triangle belongs to exactly two tetrahedra.
        tet=gmsh.model.mesh.getElementsByType(4)[1].reshape(-1,4);faces=Counter()
        for a,b,c,d in tet:
            for f in ((a,b,c),(a,b,d),(a,c,d),(b,c,d)):faces[tuple(sorted(f))]+=1
        all_nodes=[]
        for name,group in [('F2',main),('F1',sub)]:
            tri=np.concatenate([gmsh.model.mesh.getElementsByType(2,s)[1].reshape(-1,3) for s in group]);bad=sum(faces[tuple(sorted(f))]!=2 for f in tri)
            print(name,'三角形数：',len(tri),'无效面数：',bad,flush=True)
            if not len(tri) or bad:raise RuntimeError('断层拓扑检查失败')
            all_nodes.append(set(tri.ravel()))
        if not len(tet) or all_nodes[0]&all_nodes[1]:raise RuntimeError('四面体为空或断层相连')
        print('四面体数量：',len(tet),flush=True);gmsh.write(str(out/'mesh.msh'));print('断层拓扑检查通过！',flush=True)
    finally:gmsh.finalize()
if __name__=='__main__':main()
