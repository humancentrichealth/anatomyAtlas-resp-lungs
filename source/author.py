# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave59 Template B descendant, adapting the audited Wave73 native production shell."""
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys
import lung_chart as chart

HERE=Path(__file__).resolve().parent
SYNTH=Path('C:/github/synth/target-prod/debug/synth.exe')
SYNTH_SHA='8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04'
JOB='RESP-LUNGS'
PRODUCER='w76-p4-resp-bilateral-five-lobe-lungs'
SLUG='adult-bilateral-five-lobe-eighteen-segment-pulmonary-parenchyma-oblique-horizontal-fissures-hilum-and-pleural-cavities-skl2'
IRI=f'urn:qualia:anatomy:medical-atlas:respiratory:adult-reference:{SLUG}:r3'
COPYRIGHT='Copyright (c) 2026 Timothy Charles Holborn'
LICENSE='CC BY-NC-ND 4.0'
LICENSE_IRI='https://creativecommons.org/licenses/by-nc-nd/4.0/'
RIGHTS={'copyright':COPYRIGHT,'license':LICENSE,'licenseIri':LICENSE_IRI}
HEADER=f'// {COPYRIGHT}\n// {LICENSE} {LICENSE_IRI}'
NS='https://schema.qualiadb.org/medical-atlas#'
TARGETS={'airway':'bilateral-tracheobronchial-segmental-airway-lumen','right':'right-pleural-costodiaphragmatic-cavity','left':'left-pleural-costodiaphragmatic-cavity'}

def pin(path):
    path=Path(path).absolute(); data=path.read_bytes()
    return {'path':path.as_posix(),'sha256':sha256(data).hexdigest(),'bytes':len(data)}


def save(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    data=json.dumps({**RIGHTS,**value},indent=2,ensure_ascii=False)+'\n'
    with path.open('x',encoding='utf8',newline='\n') as f: f.write(data)


def native(folder,args,log):
    folder.mkdir(parents=True,exist_ok=True)
    assert pin(SYNTH)['sha256']==SYNTH_SHA
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(HERE)}
    out=subprocess.run([str(SYNTH),*map(str,args)],env=env,cwd=folder,capture_output=True,encoding='utf8',timeout=2400)
    with (folder/log).open('x',encoding='utf8') as f: f.write(out.stdout+'\n'+out.stderr)
    if out.returncode: raise RuntimeError(out.stderr)
    return out.stdout


def inv(name,operation,args):
    return f'let {name} = capability.invoke("hypermedia.{operation}",{args});'


def loft(name,rings,caps,samples=2,mode='cubic'):
    rings=[[[round(x,9) for x in p] for p in ring] for ring in rings]
    return inv(name,'manifold.loft','{sections:'+json.dumps(rings,separators=(',',':'))+
               f',interpolation:"{mode}",samples:{samples},caps:{str(caps).lower()}}}')


def assembly(name,parts):
    return inv(name,'manifold.sweep_assembly_profile','{title:"'+name+'",parts:['+
               ','.join(f'{{key:"{key}",mesh:{var}}}' for key,var in parts)+']}')


def source(rows,outputs):
    return '\n'.join([HEADER,'requires [capability("capability.invoke")];',*rows,
                      'let mut asset={files:['+',\n'.join(outputs)+']};',''])


def encode(name,mesh,iri):
    return inv(name,'manifold.compile_10d',f'{{mesh:{mesh},entity_iri:"{iri}"}}')


def produce(folder,vibe,name,inputs=()):
    folder.mkdir(parents=True,exist_ok=True)
    code=folder/'source.vibe'
    if code.exists(): assert code.read_text(encoding='utf8')==vibe
    else: code.write_text(vibe,encoding='utf8',newline='\n')
    bundle=folder/name; out=folder/'export'
    if bundle.exists(): return out
    args=['produce','--profile','files','--quality-profile','production16','--source',code,'--out',bundle,'--export-dir',out]
    for key,kind,path in inputs: args.extend(['--input',key,kind,path])
    native(folder,args,'produce.log')
    return out


def bisect(name,parent,normal,origin,positive):
    flags='clear_inner:true,clear_outer:false' if positive else 'clear_inner:false,clear_outer:true'
    return inv(name,'manifold.bisect_plane',f'{{mesh:{parent},plane_origin:{json.dumps(origin)},plane_normal:{json.dumps(normal)},fill_cap:true,{flags}}}')


def lobes():
    return [loft(side+'_'+level,getattr(chart,level)(side),True,2,'linear')
            for side in ('right','left') for level in ('lower','upper')]+[loft('right_middle',chart.middle(),True,2,'linear')]


def probe(tag):
    rows=lobes(); outputs=[]
    parts=[]
    for key,label,color in chart.LOBES:
        rows.append(encode(key+'_leaf',key,IRI+'#'+label))
        outputs.append(f'{{key:"{key}.10d",resource:{key}_leaf}}')
        parts.append(f'{{key:"{label}",mesh:{key},color:{color},shading:"flat"}}')
    rows.append(inv('display','manifold.sweep_assembly_profile','{title:"Five lobes with separated oblique and horizontal fissures",parts:['+','.join(parts)+']}'))
    outputs.extend(('{key:"lobes-display.10d",resource:display.container_10d}','{key:"lobes-display.png",resource:display.turntable_png}'))
    produce(HERE/tag,source(rows,outputs),'lobes.hmc')


def airway_mesh(outer_only=False,tapered=False):
    import bronchial_chart as bronchi
    rows=[]; parts=[]
    if tapered:
        from bronchial_wall import charts
        (outer,ends),(inner,inner_ends)=charts()
    else:
        outer,ends=bronchi.arbor(False); inner,inner_ends=bronchi.arbor(True)
    for count,edge in enumerate(outer):
        for side,rings in ([('outer',outer[edge])] if outer_only else [('outer',outer[edge]),('lumen',inner[edge][::-1])]):
            key=f'b{count}_{side}'
            rows.append(loft(key,rings,False,2,'linear'))
            parts.append((key,key))
    for count,(name,ring) in enumerate(ends.items() if not outer_only else ()):
        key=f'collar_{count}'
        rings=[inner_ends[name],ring] if name=='trachea' else [ring,inner_ends[name]]
        rows.append(loft(key,rings,False,2,'linear'))
        parts.append((key,key))
    rows.extend((assembly('airway_stitched',parts),
        inv('airway','manifold.realize_instances','{instances:{prototype:airway_stitched.mesh,points:[[0,0,0]]}}')))
    return rows


def airway_probe(tag,outer_only=False,solid=False,tapered=False):
    rows=airway_mesh(outer_only or solid,tapered)
    if solid:
        rows.append(inv('wall','manifold.solidify','{mesh:airway,thickness:0.00042,offset:-1.0}'))
    rows.append(encode('native_leaf','wall' if solid else 'airway',IRI+'#bronchial-wall'))
    produce(HERE/tag,source(rows,['{key:"airway.10d",resource:native_leaf}']),'airway.hmc')



def pleural_mesh(side,window=None,sector=False):
    from pleural_chart import layer
    key=side+'_pleura'
    return [loft(key+'_fluid_shape',layer(side,True,window,sector),True,2,'linear'),
            inv(key,'manifold.solidify','{mesh:'+key+'_fluid_shape,thickness:0.00088,offset:1.0}')]


def pleural_probe(tag):
    rows=[]; outputs=[]
    for side in ('right','left'):
        rows.extend(pleural_mesh(side))
        key=side+'_pleura'
        rows.append(encode(key+'_leaf',key,IRI+'#'+side+'-pleural-reflections'))
        outputs.append(f'{{key:"{side}.10d",resource:{key}_leaf}}')
    produce(HERE/tag,source(rows,outputs),'pleura.hmc')



def vascular_meshes():
    from hilar_chart import VESSELS,rings
    rows=[]; parts=[]
    for name in VESSELS:
        key=name.replace('-','_')
        outer=rings(name,False); inner=rings(name,True)
        sheets=[('outer',outer),('inner',inner[::-1]),('first',[inner[0],outer[0]]),('last',[outer[-1],inner[-1]])]
        for label,surface in sheets:
            rows.append(loft(key+'_'+label,surface,False,2,'linear'))
        rows.append(assembly(key,[(label,key+'_'+label) for label,_ in sheets]))
        parts.append((name,key+'.mesh'))
    return rows,parts


def hilar_probe(tag):
    rows,parts=vascular_meshes(); outputs=[]
    for key,mesh in parts:
        variable=key.replace('-','_')+'_leaf'
        rows.append(encode(variable,mesh,IRI+'#'+key))
        outputs.append(f'{{key:"{key}.10d",resource:{variable}}}')
    produce(HERE/tag,source(rows,outputs),'hilar.hmc')



def seal(name,mesh,role,res,wall,refine=None):
    extra=',refinement_bounds:'+json.dumps(refine) if refine else ''
    return inv(name,'manifold.seal_sdf_brick_10d',
       f'{{mesh:{mesh},entity_iri:"{IRI}",wall_iri:"{IRI}#{wall}",lumen_iri:"{IRI}#{role}",'
       f'resolution:{res},padding:0.003,narrow_band_voxels:4.0{extra}}}')


def local_pleura(tag,side,sector=False):
    rows=pleural_mesh(side,(-.130,-.091),sector)
    limits=[[-.19,-.122,-.12],[-.035,-.102,.097]] if side=='right' else [[.035,-.122,-.12],[.19,-.102,.097]]
    rows.append(seal('sealed',side+'_pleura',TARGETS[side],48,side+'-registered-pleural-reflection-wall',limits))
    produce(HERE/tag,source(rows,[f'{{key:"{side}.10d",resource:sealed.asset}}',f'{{key:"{side}.sdfb",resource:sealed.field}}']),'pleural-field.hmc')



def proximal_airway(limit="main"):
    import bronchial_chart as bronchi
    chart_rows,_=bronchi.arbor(False)
    if limit=="wall-only-tracheal":
        selected={('trachea','carina'):chart_rows[('trachea','carina')][2:-3]}
    else:
        selected={k:(v if k==('trachea','carina') else v[:7]) for k,v in chart_rows.items()
                  if k[0] in ('trachea','carina')}
    rows=[];parts=[]
    for i,rings in enumerate(selected.values()):
        var=f'airway_proximal_{i}'
        rows.append(loft(var,rings,False,2,'linear'))
        parts.append((var,var))
    rows.extend((assembly('proximal_open_rings',parts),
        inv('proximal_open','manifold.realize_instances','{instances:{prototype:proximal_open_rings.mesh,points:[[0,0,0]]}}'),
        inv('proximal_wall','manifold.solidify','{mesh:proximal_open,thickness:0.00072,offset:-1.0}')))
    return rows


def rig(leaf):
    import bronchial_chart as bronchi
    names=[('pulmonary-inflation-reference-frame',None),('right-hemithorax',0),('left-hemithorax',0),('tracheobronchial-root',0)]
    slots={'right':1,'left':2,'trachea':3}
    for side,key in (('right',TARGETS['right']),('left',TARGETS['left'])):
        names.append((key,slots[side]))
    names.append((TARGETS['airway'],3))
    for key,label,_ in chart.LOBES:
        slots[label]=len(names);names.append((label,slots[key.split('_')[0]]))
    for children in bronchi.TREE.values():
        for key in children:
            parent=slots[bronchi.PARENT[key]]
            slots[key]=len(names); names.append((key+'-bronchial-registration',parent))
    for key,(lobe,label) in bronchi.SEGMENTS.items():
        names.append((key+'-segmental-territory',slots[lobe+'-lobe']))
    rows=[]
    for name,parent in names:
        moving=name in ('right-hemithorax','left-hemithorax','right-lower-lobe','left-lower-lobe')
        item={'iri':IRI+'#'+name,'swing_twist_rad':[.034,.026,-.012,.012] if moving else [0.,0.,0.,0.],
              'confidence_q8':176,'epistemic_tier':6,'solver_regime':0}
        if parent is not None:item['parent']=parent
        rows.append('{'+','.join(k+':'+json.dumps(v,separators=(',',':')) for k,v in item.items())+'}')
    return inv('rigged','kinetics.compile_skl2_rig','{source:'+leaf+',joints:['+','.join(rows)+']}')


def whole_geometry(tag,make_field=False):
    rows=lobes()+proximal_airway()
    for side in ('right','left'):
        rows+=pleural_mesh(side)
    parts=[(label,key) for key,label,_ in chart.LOBES]+[('right-pleural-reflections','right_pleura'),('left-pleural-reflections','left_pleura'),('proximal-airway','proximal_wall')]
    rows.append(assembly('primary_lungs',parts))
    if make_field:
        rows.append(seal('sealed','primary_lungs.mesh','unassigned-composite-lung-space',56,'pulmonary-and-pleural-tissue'))
        rows.append(rig('sealed.asset'))
        outputs=[f'{{key:"{SLUG}.10d",resource:rigged.container_10d}}',f'{{key:"{SLUG}.sdfb",resource:sealed.field}}']
    else:
        rows.append(encode('model','primary_lungs.mesh',IRI))
        outputs=['{key:"mounted.10d",resource:model}']
    produce(HERE/tag,source(rows,outputs),'whole.hmc')


def local_airway(tag):
    rows=proximal_airway('wall-only-tracheal')
    rows.append(seal('sealed','proximal_wall',TARGETS['airway'],48,'registered-tracheal-wall',[[-.015,.117,-.040],[.015,.137,-.007]]))
    produce(HERE/tag,source(rows,['{key:"airway.10d",resource:sealed.asset}','{key:"airway.sdfb",resource:sealed.field}']),'airway-field.hmc')



def sac_mesh(side):
    from parietal_chart import skin
    key=side+'_sac'
    return [loft(key+'_external',skin(side,True),True,2,'linear'),
            loft(key+'_internal',skin(side,False)[::-1],True,2,'linear'),
            assembly(key,[('parietal-support',key+'_external'),('parietal-pleural-face',key+'_internal')])]


def whole_sac_geometry(tag,make_field=False):
    rows=lobes()+proximal_airway()
    for side in ('right','left'):
        rows+=sac_mesh(side)
    parts=[(label,key) for key,label,_ in chart.LOBES]+[(side+'-parietal-wall',side+'_sac.mesh') for side in ('right','left')]+[('proximal-airway','proximal_wall')]
    rows.append(assembly('primary_lungs',parts))
    if make_field:
        rows.append(seal('sealed','primary_lungs.mesh','unassigned-composite-lung-space',56,'pulmonary-and-pleural-tissue'))
        rows.append(rig('sealed.asset'))
        outputs=[f'{{key:"{SLUG}.10d",resource:rigged.container_10d}}',f'{{key:"{SLUG}.sdfb",resource:sealed.field}}']
    else:
        rows.append(encode('model','primary_lungs.mesh',IRI))
        outputs=['{key:"mounted.10d",resource:model}']
    produce(HERE/tag,source(rows,outputs),'whole.hmc')


def sac_field(tag,side,make_field=False):
    rows=lobes()+sac_mesh(side)
    parts=[(label,key) for key,label,_ in chart.LOBES if key.startswith(side+'_')]+[('parietal-reflection',side+'_sac.mesh')]
    rows.append(assembly('hemi_pleural',parts))
    if make_field:
        limits=[[-.186,-.137,-.121],[-.025,-.076,.10]] if side=='right' else [[.025,-.137,-.121],[.186,-.076,.10]]
        rows.append(seal('sealed','hemi_pleural.mesh',TARGETS[side],48,side+'-parietal-visceral-boundaries',limits))
        outputs=[f'{{key:"{side}.10d",resource:sealed.asset}}',f'{{key:"{side}.sdfb",resource:sealed.field}}']
    else:
        rows.append(encode('proof','hemi_pleural.mesh',IRI+'#'+side+'-hemithorax'))
        outputs=[f'{{key:"{side}.10d",resource:proof}}']
    produce(HERE/tag,source(rows,outputs),'sac.hmc')

def sac_basal_local(tag,side,coarse=False):
    from parietal_chart import skin
    # Cropped same-coordinate surfaces. The caps stop the window cranial to
    # the scored section and preserve the exact basal chart strip.
    external=[r for r in skin(side,True) if max(p[1] for p in r)<-.079]
    interior=[r for r in skin(side,False) if max(p[1] for p in r)<-.090]
    lobe=chart.lower(side)[:7]
    assert len(external)>len(interior)>=8 and len(lobe)==7
    rows=[loft('basal_external',external,True,2,'linear'),
          loft('basal_internal',interior[::-1],True,2,'linear'),
          loft('basal_lobar_wall',lobe,True,2,'linear'),
          assembly('pleural_window',[(x,x) for x in ('basal_external','basal_internal','basal_lobar_wall')])]
    limits=[[-.186,-.136,-.121],[-.025,-.099,.10]] if side=='right' else [[.025,-.136,-.121],[.186,-.099,.10]]
    rows.append(seal('sealed','pleural_window.mesh',TARGETS[side],48,side+'-parietal-visceral-basal-walls',None if coarse else limits))
    produce(HERE/tag,source(rows,[f'{{key:"{side}.10d",resource:sealed.asset}}',f'{{key:"{side}.sdfb",resource:sealed.field}}']),'sac-basal-window.hmc')

def whole_sac_resampled(tag):
    from parietal_chart import skin
    rows=lobes()+proximal_airway()
    for side in ('right','left'):
        rows+=sac_mesh(side)
    body=[(label,key) for key,label,_ in chart.LOBES]+[(side+'-parietal-wall',side+'_sac.mesh') for side in ('right','left')]+[('proximal-airway','proximal_wall')]
    rows.extend((assembly('primary_lungs',body),encode('base','primary_lungs.mesh',IRI)))
    sampled=[]
    for side in ('right','left'):
        local=[('lower',chart.lower(side)),('upper',chart.upper(side)),
               ('parietal_outer',skin(side,True)),('parietal_inner',skin(side,False)[::-1])]
        if side=='right':local.append(('middle',chart.middle()))
        for name,rings in local:
            # Same underlying chart stations and orientations. Reduce only the
            # angular tessellation to the 56-lattice sampling optic.
            key=side+'_'+name+'_sampling'
            stride=3
            rows.append(loft(key,[r[::stride] for r in rings],True,2,'linear'))
            sampled.append((key,key))
    sampled.append(('proximal-airway','proximal_wall'))
    rows.append(assembly('sampled_whole',sampled))
    rows.append(encode('sampling_mesh','sampled_whole.mesh',IRI+'#whole-56-field-sampling-optic'))
    rows.append(inv('sealed','manifold.seal_sdf_brick_10d',
       '{mesh:sampled_whole.mesh,base_10d:base,wall_iri:"'+IRI+'#pulmonary-and-pleural-tissue",'
       'lumen_iri:"'+IRI+'#unassigned-composite-lung-space",resolution:56,padding:0.003,narrow_band_voxels:4.0}'))
    rows.append(rig('sealed.asset'))
    outputs=[f'{{key:"{SLUG}.10d",resource:rigged.container_10d}}',f'{{key:"{SLUG}.sdfb",resource:sealed.field}}',
             '{key:"whole-sampling-optic.10d",resource:sampling_mesh}']
    produce(HERE/tag,source(rows,outputs),'native-whole.hmc')

if __name__=='__main__':
    if sys.argv[1]=='airway':
        airway_probe(sys.argv[2],len(sys.argv)>3 and sys.argv[3]=='outer',len(sys.argv)>3 and sys.argv[3]=='solid',len(sys.argv)>3 and sys.argv[3]=='tapered')
    elif sys.argv[1]=='pleura':
        pleural_probe(sys.argv[2])
    elif sys.argv[1]=='pleural-field':
        local_pleura(sys.argv[2],sys.argv[3],len(sys.argv)>4)
    elif sys.argv[1]=='hilum':
        hilar_probe(sys.argv[2])
    elif sys.argv[1]=='whole':
        whole_geometry(sys.argv[2],len(sys.argv)>3)
    elif sys.argv[1]=='airway-field':
        local_airway(sys.argv[2])
    elif sys.argv[1]=='whole-sac':
        whole_sac_geometry(sys.argv[2],len(sys.argv)>3)
    elif sys.argv[1]=='whole-sac-resampled':
        whole_sac_resampled(sys.argv[2])
    elif sys.argv[1]=='sac-local':
        sac_basal_local(sys.argv[2],sys.argv[3],len(sys.argv)>4)
    elif sys.argv[1]=='sac':
        sac_field(sys.argv[2],sys.argv[3],len(sys.argv)>4)
    else:
        probe(sys.argv[1])
