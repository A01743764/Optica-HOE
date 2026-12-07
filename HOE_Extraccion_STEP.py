"""FreeCAD macro/script: nominal windshield geometry, no mesh fitting.
Run in FreeCAD console with exec(compile(open(path,'rb').read(),path,'exec')).
All CAD lengths in mm; CSV names explicitly specify units. Original document unchanged.
Optional console globals: HOE_CENTRO_MM=(x,y,z), HOE_STL_PATH, HOE_N=41.
"""
import FreeCAD as App
import Part
import csv
import json
import math
import re
import struct
from pathlib import Path
from datetime import datetime

V = App.Vector
N = int(globals().get('HOE_N', 41))
if N < 21 or N % 2 != 1 or (N-1) % 4:
    raise ValueError('HOE_N debe ser 4k+1, >=21 (por ejemplo 41, 81).')
NREF = V(0.474616, -0.009560, -0.880141)
HALF = 10.0
LAMBDA_MM = 0.000532
# Numerical diagnostic tolerances, NOT manufacturing specifications.
MERGE = 0.0001  # mm, duplicate intersections
REPROJ = 0.0005 # mm, point-on-surface check
INTERFACE = 0.05 # mm, flag gaps/overlaps
IDS = ['Part__Feature035', 'Part__Feature036', 'Part__Feature037']
LABELS = ['COMPOUND036','COMPOUND037','COMPOUND038']

def xyz(v):
    return [float(v.x), float(v.y), float(v.z)]

def unit(v):
    if v.Length < 1e-14:
        raise ValueError('Vector nulo')
    return v / v.Length

def scale(v,s):
    return v * float(s)

def radius(k):
    return 1/k if abs(k)>1e-12 else None

def csvout(path, rows, fields=None):
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)

def stl_center(path):
    # Exact centroid selection rule of HOE_Final_CentroOriginal.m, STL mm.
    data = path.read_bytes()
    tris = []
    if len(data)>=84 and 84+50*struct.unpack_from('<I',data,80)[0]==len(data):
        for a in struct.iter_unpack('<12fH',data[84:]):
            tris.append((a[3:6],a[6:9],a[9:12]))
    else:
        vs = [tuple(map(float,m)) for m in re.findall(rb'vertex\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)',data,re.I)]
        if not vs or len(vs)%3: raise ValueError('STL no reconocido')
        tris = list(zip(vs[::3],vs[1::3],vs[2::3]))
    lo=[min(p[j] for t in tris for p in t) for j in range(3)]
    hi=[max(p[j] for t in tris for p in t) for j in range(3)]
    mid=[(a+b)/2 for a,b in zip(lo,hi)]
    centers=[tuple(sum(p[j] for p in t)/3 for j in range(3)) for t in tris]
    i=min(range(len(centers)), key=lambda i:sum((centers[i][j]-mid[j])**2 for j in range(3)))
    return V(*centers[i]),i+1

def world_shape(obj):
    s=obj.Shape.copy()
    # Shape already includes object's own placement; apply ancestors only.
    parent=obj.getGlobalPlacement().multiply(obj.Placement.inverse())
    s.Placement=parent.multiply(s.Placement)
    return s

def line(p,n,length=20):
    return Part.makeLine(p-scale(n,length),p+scale(n,length))

def intersections(shape,p,n,length=20):
    sec=shape.section(line(p,n,length))
    if len(sec.Edges):
        raise RuntimeError('Interseccion no puntual; revisar geometria')
    hits=sorted([(float((v.Point-p).dot(n)),v.Point) for v in sec.Vertexes],key=lambda z:z[0])
    unique=[]
    for t,q in hits:
        if not unique or abs(t-unique[-1][0])>MERGE:
            unique.append((t,q))
    return unique

def face_hits(faces,p,n,length=20):
    hits=[]
    for i,f in faces:
        for t,q in intersections(f,p,n,length):
            hits.append((t,q,i,f))
    return sorted(hits,key=lambda z:z[0])

def pick_surface(faces,p,n,length=20):
    hits=face_hits(faces,p,n,length)
    if not hits: raise ValueError('Sin interseccion con caras interiores 34/35')
    if hits[-1][0]-hits[0][0]>MERGE:
        raise ValueError('Intersecciones interiores ambiguas: '+str([h[0] for h in hits]))
    t,q,i,f=hits[0]
    u,v=f.Surface.parameter(q)
    if (f.valueAt(u,v)-q).Length>REPROJ:
        raise ValueError('Error de reproyeccion parametrica')
    if not f.isInside(q,REPROJ,True):
        raise ValueError('Punto fuera de cara recortada')
    normal=unit(f.normalAt(u,v))
    if normal.dot(n)<0: normal=-normal
    k=sorted(1000*float(a) for a in f.curvatureAt(u,v))
    # API curvature uses underlying parametric surface orientation, not necessarily face normal.
    # Export raw signs and independently derive signed Hessian from sampled height.
    seam_angle=0.0
    for _,q2,_,f2 in hits[1:]:
        u2,v2=f2.Surface.parameter(q2)
        n2=unit(f2.normalAt(u2,v2))
        seam_angle=max(seam_angle,math.degrees(math.acos(min(1,max(-1,abs(normal.dot(n2)))))))
    return t,q,i,normal,k,len(hits),seam_angle

def hessian(sample,d):
    z=sample(0,0); xp=sample(d,0); xm=sample(-d,0); yp=sample(0,d); ym=sample(0,-d)
    a=(xp-2*z+xm)/d**2; c=(yp-2*z+ym)/d**2
    b=(sample(d,d)-sample(d,-d)-sample(-d,d)+sample(-d,-d))/(4*d*d)
    mean=(a+c)/2; spread=math.hypot((a-c)/2,b)
    return {'step_mm':d,'slope_x':(xp-xm)/(2*d),'slope_y':(yp-ym)/(2*d),
            'kxx_m_inv':1000*a,'kxy_m_inv':1000*b,'kyy_m_inv':1000*c,
            'k_min_m_inv':1000*(mean-spread),'k_max_m_inv':1000*(mean+spread),
            'max_direction_deg_from_x':0.5*math.degrees(math.atan2(2*b,a-c))}

def main():
    doc=App.ActiveDocument
    if doc is None: raise RuntimeError('Abrir Parabrisas_Vitro.FCStd primero')
    base=Path(doc.FileName).parent if doc.FileName else Path.home()/'Downloads'/'Optica'
    out=base/('resultados_Extraccion_STEP_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    out.mkdir(parents=True,exist_ok=False)
    objs=[doc.getObject(i) for i in IDS]
    if any(o is None for o in objs): raise RuntimeError('No se encontraron los tres nombres internos esperados')
    shapes=[world_shape(o) for o in objs]
    inventory=[]
    for o,s,label in zip(objs,shapes,LABELS):
        if o.Label!=label or len(s.Solids)!=1 or len(s.Faces)!=68 or not s.isValid():
            raise RuntimeError('Componente distinto del inventario validado: '+o.Label)
        inventory.append(dict(name=o.Name,label=o.Label,area_mm2=s.Area,volume_mm3=s.Volume,thickness_global_mm=2*s.Volume/s.Area))
    csvout(out/'capas_globales.csv',inventory)
    faces=[(i,shapes[2].Faces[i-1]) for i in (34,35)]
    if any(type(f.Surface).__name__!='BSplineSurface' or f.Area<500000 for _,f in faces):
        raise RuntimeError('Face34/35 no coincide con el inventario validado')
    # Verify world coordinates against actual diagnostic point reported by user.
    f=faces[1][1]; qcheck=f.valueAt(451.0902266822518,329.057371026192)
    refcheck=V(576.4344345908216,-346.5178295363547,907.8205546678886)
    if (qcheck-refcheck).Length>0.1:
        raise RuntimeError('Coordenadas globales distintas de la sesion reportada; revisar Placement')
    manual=globals().get('HOE_CENTRO_MM')
    stl=Path(globals().get('HOE_STL_PATH',base/'parabrisas.stl'))
    if manual is not None:
        seed=V(*manual); source='centro original indicado por usuario (mm)'; tri=None
    elif stl.is_file():
        seed,tri=stl_center(stl); source='centro triangulo STL con regla MATLAB original'
    else:
        seed=V(510.573,10.715,887.044); tri=None
        source='aproximacion central: centro desplazado de Geometria, NO centro original exacto'
        print('AVISO: falta STL o HOE_CENTRO_MM; usando referencia central aproximada.')
    nref=unit(NREF)
    _,center,face_id,n,kraw,_,_=pick_surface(faces,seed,nref,30)
    ex=unit(V(0,0,1).cross(n)); ey=unit(n.cross(ex))
    print('Centro semilla mm:',seed,'|',source,'| triangulo:',tri)
    print('Centro sobre cara interior mm:',center,'| Face',face_id,'| traslado mm:',(center-seed).Length)
    print('Normal hacia habitaculo (hipotesis):',n)
    print('Curvaturas API (1/m):',kraw,'| radios absolutos m:',[abs(radius(k)) if radius(k) is not None else None for k in kraw])
    def thickness(p,normal,tag):
        rows=[]
        for o,s in zip(objs,shapes):
            hits=intersections(s,p,normal)
            ts=[t for t,_ in hits]
            valid=len(ts)==2 and ts[1]>ts[0]
            rows.append(dict(point=tag,component=o.Label,hits=len(ts),positions_mm=';'.join(format(t,'.12g') for t in ts),
                             t_min_mm=ts[0] if valid else None,t_max_mm=ts[-1] if valid else None,
                             thickness_mm=ts[-1]-ts[0] if valid else None))
        valid=all(r['hits']==2 and r['thickness_mm'] is not None for r in rows)
        if valid:
            ordered=sorted(rows,key=lambda r:r['t_min_mm'])
            gaps=[ordered[i+1]['t_min_mm']-ordered[i]['t_max_mm'] for i in (0,1)]
            correct=[r['component'] for r in ordered]==LABELS and abs(ordered[-1]['t_max_mm'])<REPROJ
            valid=correct and max(map(abs,gaps))<=INTERFACE
            info=dict(point=tag,order=';'.join(r['component'] for r in ordered),gap_1_mm=gaps[0],gap_2_mm=gaps[1],total_span_mm=ordered[-1]['t_max_mm']-ordered[0]['t_min_mm'],valid=valid)
        else:
            info=dict(point=tag,order='',gap_1_mm=None,gap_2_mm=None,total_span_mm=None,valid=False)
        return rows,info
    thick,checks=thickness(center,n,'center')
    csvout(out/'espesores_centro.csv',thick)
    checks_list.append(checks)
    print('Intersecciones centrales:',checks)
    if not checks['valid']:
        print('AVISO: orden, interfaces o numero de intersecciones no confirmados; revisar CSV.')
    def sample(x,y):
        p=center+scale(ex,x)+scale(ey,y)
        return pick_surface(faces,p,n,10)
    rows=[]; valid_points={}; errors=[]
    for j in range(N):
        y=-HALF+2*HALF*j/(N-1)
        for i in range(N):
            x=-HALF+2*HALF*i/(N-1)
            row=dict(i=i,j=j,x_mm=x,y_mm=y,valid=0,h_mm=None,h_um=None,X_mm=None,Y_mm=None,Z_mm=None,
                     nx=None,ny=None,nz=None,n_local_x=None,n_local_y=None,n_local_z=None,
                     k_api_min_m_inv=None,k_api_max_m_inv=None,face=None,face_hits=None,seam_normal_deg=None,error='')
            try:
                t,q,fi,nq,k,nh,sa=sample(x,y)
                row.update(valid=1,h_mm=t,h_um=1000*t,X_mm=q.x,Y_mm=q.y,Z_mm=q.z,nx=nq.x,ny=nq.y,nz=nq.z,
                           n_local_x=nq.dot(ex),n_local_y=nq.dot(ey),n_local_z=nq.dot(n),
                           k_api_min_m_inv=k[0],k_api_max_m_inv=k[1],face=fi,face_hits=nh,seam_normal_deg=sa)
                valid_points[i,j]=row
                if i in (0,N//2,N-1) and j in (0,N//2,N-1) and (i,j)!=(N//2,N//2):
                    try:
                        rr,cc=thickness(q,nq,f'{i},{j}'); thick.extend(rr); checks_list.append(cc)
                    except Exception as e:
                        errors.append(f'espesor {i},{j}: {e}')
            except Exception as e:
                row['error']=str(e)
            rows.append(row)
        if j%5==0 or j==N-1: print(f'Mapa: fila {j+1}/{N}; validos {len(valid_points)}')
    csvout(out/'mapa_HOE.csv',rows)
    csvout(out/'espesores_locales.csv',thick)
    csvout(out/'interfaces_locales.csv',checks_list)
    coverage=len(valid_points)/(N*N)
    hess=[]
    for d in (2.,1.,.5):
        try: hess.append(hessian(lambda x,y:sample(x,y)[0],d))
        except Exception as e: errors.append('Hessiana: '+str(e))
    if hess: csvout(out/'curvatura_diferencial.csv',hess)
    # Nested grid interpolation check: fine midpoint versus bilinear coarse neighbors.
    residual=[]
    for j in range(1,N-1,2):
        for i in range(1,N-1,2):
            ids=[(i,j),(i-1,j-1),(i-1,j+1),(i+1,j-1),(i+1,j+1)]
            if all(p in valid_points for p in ids):
                a=[valid_points[p]['h_mm'] for p in ids]; residual.append(a[0]-sum(a[1:])/4)
    rms=lambda a:math.sqrt(sum(v*v for v in a)/len(a)) if a else None
    interp=rms(residual)
    phase_factor=2*math.pi/LAMBDA_MM*(1+math.cos(math.radians(30)))
    hs=[r['h_mm'] for r in valid_points.values()]
    avg=sum(hs)/len(hs) if hs else None
    phase_rms=phase_factor*rms([h-avg for h in hs]) if hs else None
    all_layers=(len(checks_list)==9 and all(c['valid'] for c in checks_list))
    info=dict(document=doc.FileName,source_center=source,original_triangle=tri,seed_mm=xyz(seed),center_mm=xyz(center),
              displacement_mm=(center-seed).Length,face=face_id,R_rows=[xyz(ex),xyz(ey),xyz(n)],
              k_api_m_inv=kraw,principal_radius_abs_m=[abs(radius(k)) if radius(k) is not None else None for k in kraw],
              api_sign_warning='raw parametric curvature; signed local Hessian in separate CSV',
              grid_N=N,grid_step_mm=20/(N-1),coverage=coverage,layer_order_checks=all_layers,
              interface_tolerance_mm=INTERFACE,duplicate_tolerance_mm=MERGE,reprojection_tolerance_mm=REPROJ,
              interpolation_test_points=len(residual),interpolation_rms_nm=interp*1e6 if interp is not None else None,
              interpolation_phase_rms_rad=phase_factor*interp if interp is not None else None,
              interpolation_max_nm=max(map(abs,residual))*1e6 if residual else None,
              seam_max_normal_deg=max((r['seam_normal_deg'] for r in valid_points.values()),default=None),
              nominal_height_range_um=[1000*min(hs),1000*max(hs)] if hs else None,
              nominal_phase_rms_rad=phase_rms,hessian=hess,errors=errors,
              normal_reference='inferred from CAD layer order and previously corrected normal; confirm cabin visually',
              nominal_only=True, optical_precision_certified=False,
              geometric_export_candidate=coverage==1 and all_layers and len(hess)==3 and not errors)
    with (out/'geometria_STEP.json').open('w',encoding='utf-8') as f: json.dump(info,f,indent=2,allow_nan=False)
    print('Cobertura:',coverage,'| interfaces validas:',all_layers)
    print('Hessianas:',hess)
    print('Error interpolacion bilineal RMS nm:',info['interpolation_rms_nm'])
    print('Candidato geometrico:',info['geometric_export_candidate'],'| NO precision optica certificada')
    print('Resultados:',out)

# Keep diagnostics local to this execution; no change to the CAD document.
checks_list=[]
# Initialize center check list inside main by sharing the module list.
# (Center inserted before scanning below.)
main()
