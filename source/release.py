# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze native bilateral lung anatomy after geometric, semantic, and strict replay checks."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import io
import json
import os
import struct
import subprocess
import sys

import author as a
from attachment import registered_targets
from bronchial_chart import SEGMENTS
from hilar_chart import VESSELS
from lung_chart import LOBES
from parietal_chart import BASAL_EXTRA, COSTAL_GAP
from proof_measure import exact_cap_cut, flood, topology_receipt
from sections import CONTROLS, SECTIONS, pack_sections, read_sections
from semantics import author_semantics, text
from topology import read_cbor, sha_mesh

SCOPE=('Five physically distinct adult lobes and true fissural separations, with 18 registered bronchopulmonary '
       'territories, bilateral mediastinal pleural sleeves and costodiaphragmatic recesses, and an active same-frame '
       'complete bronchial and six-channel pulmonary hilar composition. The native signed primary contains the '
       'proximal tracheobronchial geometry, both pleural regions and each lung lobe.')
OPEN_SCOPE=('A representative engineering anatomy and movement chart. Ordinary costal pleural liquid film and '
            'dependent recess dimensions are deliberately enlarged for teaching and field resolution. The primary '
            'uses a continuous supporting parietal wall. Individual hilar reflection and terminal acinar continuum '
            'are simplified. Distal airways and pulmonary vascular roots have separately active registered native '
            'geometry. Patient anatomy, pressure or transport calibration, and clinical deployment remain open.')


def ensure(path,value):
    if path.exists():return json.loads(path.read_bytes())
    a.save(path,value);return value


def check_model(folder,leaf,graph,shape):
    env={**os.environ,'SYNTH_INPUT_ROOT':'C:/github','SYNTH_OUTPUT_ROOT':str(a.HERE)}
    fields=[
        ('height_or_length_m',.32,'Derived'),('body_mass_kg','Unknown','Unknown'),
        ('cortical_bmd_g_cm3','Unknown','Unknown'),
        ('kinematic_solver_regime','Synthetic registered pulmonary poses','ModelAssumption'),
        ('joint_swing_twist_limits',[.034,.026,-.012,.012],'ModelAssumption'),
        ('musculotendon_actuation_pathways','Reference length gains with fixed hilar pivots','ModelAssumption'),
        ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]
    arguments={'subject_class':'HumanAnatomy','asset_10d_path':str(leaf),'data_ttl':graph,'shapes_ttl':shape,
               'fields':[{'name':k,'value':v,'claim_basis':b} for k,v,b in fields]}
    messages=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26',
               'capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
             {'jsonrpc':'2.0','method':'notifications/initialized'},
             {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':arguments}}]
    records=subprocess.run([str(a.SYNTH),'mcp'],cwd=folder,env=env,input='\n'.join(map(json.dumps,messages))+'\n',
                 capture_output=True,encoding='utf8',timeout=180,check=True)
    reply=next(r['result'] for r in map(json.loads,filter(lambda l:l.startswith('{'),records.stdout.splitlines())) if r.get('id')==2)
    report=reply.get('structuredContent') or json.loads(reply['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    return report

def authenticate_member_bytes(bundle,output,expected):
    with bundle.open('rb') as stream:
        header=stream.read(64)
        assert header[:4]==b'QBDL'
        index_at,index_size=struct.unpack_from('<QQ',header,12)
        stream.seek(index_at); index=read_cbor(io.BytesIO(stream.read(index_size)))
        entries={r['key']:r for r in index}
        observed={}
        for name in expected:
            member=entries['outputs/'+name]
            stream.seek(member['offset']);blob=stream.read(member['length']);h=sha256(blob).hexdigest()
            assert member['offset']+member['length']<=index_at and h==bytes(member['sha256']).hex()==a.pin(output/name)['sha256']
            observed['outputs/'+name]=h
        return observed

def release(names):
    root=a.HERE
    whole,airway,right,left,arbor,hila,regional,lobes,inflation=(root/n for n in names)
    paths={k:d/'export'/(key+'.10d') for k,d,key in (
                ('whole',whole,a.SLUG),('airway',airway,'airway'),('right',right,'right'),('left',left,'left'))}
    semantic= root/'canonical'
    cut_root=root/('native-final-cuts-contracted-ends' if right.name.endswith('-e') else 'native-final-cuts')
    out=cut_root/'export' if (cut_root/'native-cut-counts.json').exists() else pack_sections(cut_root,paths)
    descriptors=read_sections(out,paths)
    for k in CONTROLS:
        assert descriptors[k]['rawRegion1Triangles']>=200,(k,descriptors[k])
    caps={}
    for k,(role,plane) in SECTIONS.items():
        pp=root/('physical-cap-'+role+('-contracted-ends' if role in ('right','left') and right.name.endswith('-e') else '')+'.json')
        caps[k]=json.loads(pp.read_bytes()) if pp.exists() else ensure(pp,exact_cap_cut(descriptors[k]))
        assert caps[k]['leafSha256']==descriptors[k]['sourceLeaf']['sha256']
        assert caps[k]['offTargetComponents']==0,caps[k]
    cap_files={k:root/('physical-cap-'+role+('-contracted-ends' if role in ('right','left') and right.name.endswith('-e') else '')+'.json') for k,(role,_) in SECTIONS.items()}
    signs_file=root/('pleura-separated-signs-contracted-ends.json' if right.name.endswith('-e') else 'pleura-separated-signs.json')
    if not signs_file.exists():
        from pleural_proof import measure
        measure(root/'mounted-sac-a/export/mounted.10d',paths['right'],paths['left'],signs_file.name)
    proofs={}
    for role,leaf in {'whole':paths['whole'],'airway':arbor/'export/airway.10d',
                      'right':paths['right'],'left':paths['left']}.items():
        report=root/('native-topology-'+role+'.json')
        if role=='whole' and not report.exists():
            mounted_report=root/'mounted-parietal-topology-replay.json'
            mounted=json.loads(mounted_report.read_bytes())
            assert sha_mesh(leaf)==sha_mesh(Path(mounted['asset']['path']))
            ensure(report,{**mounted,'asset':a.pin(leaf),'identicalPhysicalMeshSha256':sha_mesh(leaf),
                           'identicalGeometrySourceProof':a.pin(mounted_report)})
        proofs[role]=json.loads(report.read_bytes()) if report.exists() else ensure(report,topology_receipt(leaf))
        assert proofs[role]['asset']['sha256']==a.pin(leaf)['sha256']
    attachments=registered_targets(lobes/'export')
    assert len(attachments)==18 and all(v['contains']==[v['receivingLobe']] and len(v['registeredInteriorStations'])==5 for v in attachments.values()),attachments
    attachment_report=root/'eighteen-exact-lobar-placements.json'
    ensure(attachment_report,{'attachments':attachments,'nativeAirway':a.pin(arbor/'export/airway.10d'),
        'lobarSources':{k:a.pin(lobes/'export'/(k+'.10d')) for k,_,_ in LOBES}})
    compose={
        'complete-distal-airway':('components/complete-bilateral-segmental-airway-wall.10d',arbor/'export/airway.10d'),
        **{name:('components/'+name+'.10d',hila/'export'/(name+'.10d')) for name in VESSELS},
        'bronchovascular-combined-view':('anatomical-views/bronchovascular-combined.10d',regional/'export/hilar-anatomical-view.10d'),
        'five-lobe-registered-view':('anatomical-views/five-lobe-registered.10d',lobes/'export/lobes-display.10d'),
        'registered-exposed-parenchyma-view':('anatomical-views/registered-exposed-parenchyma.10d',regional/'export/cutaway-anatomical-view.10d')}
    composition={k:{'member':'outputs/'+member,**a.pin(filepath)} for k,(member,filepath) in compose.items()}
    active_manifest=root/'active-native-composition.json'
    hilar_witness=root/'hilar-native-crossings.json'
    if not hilar_witness.exists():
        from topology import decode_geometry
        from crossings import surface_pair_screen
        geometry=compose['bronchovascular-combined-view'][1]
        verts,faces=decode_geometry(geometry)
        vertex_map={}
        weld=[vertex_map.setdefault(vertex,len(vertex_map)) for vertex in verts]
        crossings=surface_pair_screen(list(vertex_map),[tuple(weld[i] for i in tri) for tri in faces])
        assert crossings['crossingPairs']==0,crossings
        ensure(hilar_witness,{'asset':a.pin(geometry),'properCrossingScreen':crossings})
    ensure(active_manifest,{'assetId':a.IRI,'graphAssemblyIri':a.IRI+'#active-bronchovascular-assembly',
       'frame':'Identity metre frame, x left, y superior, z anterior',
       'placement':{'translationMetres':[0,0,0],'rigidQuaternionXYZW':[0,0,0,1]},
       'initialVisibility':'whole-lung-primary','layerChoice':'registered-exposed-parenchyma-view',
       'runtimeEntryPoint':'outputs/authoring/replay_active_composition.py',
       'airwayScope':{'signedPrimary':'proximal-airway-wall','fullNativeComponent':'complete-distal-airway'},
       'constituents':composition})
    scales={'designedCostalFilmMetres':COSTAL_GAP,'maximumAdditionalBasalClearanceMetres':BASAL_EXTRA}
    graph,shape=author_semantics(semantic,descriptors,scales,composition)
    package_paths={
         a.SLUG+'.10d':paths['whole'],a.SLUG+'.sdfb':paths['whole'].with_suffix('.sdfb'),
         **{member:p for member,p in compose.values()},
         'anatomical-views/five-lobe-registered.png':lobes/'export/lobes-display.png',
         'anatomical-views/bronchovascular-combined.png':regional/'export/hilar-anatomical-view.png',
         'anatomical-views/registered-exposed-parenchyma.png':regional/'export/cutaway-anatomical-view.png',
         **{k:semantic/k for k in ('element.n3','element.q42',a.SLUG+'.q42','element.shacl.ttl',
                                'element.shex','element.rules.n3','authorship.n3','manifest.q42.yaml','native-semantic-replay.json')}}
    for role in ('airway','right','left'):
        for ext in ('.10d','.sdfb'):package_paths['registered/'+role+ext]=paths[role].with_suffix(ext)
        package_paths['authoring/'+role+'.vibe']=paths[role].parent.parent/'source.vibe'
        physical_window=paths[role].parent.parent/'exact-paired-wall-registration.json'
        if physical_window.exists():
            package_paths['verification/'+role+'-exact-paired-wall-registration.json']=physical_window
        package_paths['verification/physical-cap-'+role+'.json']=next(cap_files[key] for key,(r,_) in SECTIONS.items() if r==role)
    for name in ('whole-sampling-optic.10d',):
        pp=whole/'export'/name
        if pp.exists(): package_paths['registered/'+name]=pp
    if (root/'whole-56-sampling-registration.json').exists():
        package_paths['verification/whole-56-sampling-registration.json']=root/'whole-56-sampling-registration.json'
    package_paths['verification/hilar-native-crossings.json']=hilar_witness
    package_paths['verification/native-rig-field-readback.json']=root/'native-rig-field-readback.json'
    package_paths['verification/whole-56-neutral-signed-replay.json']=root/'whole-56-neutral-signed-replay.json'
    for k in descriptors:
        p='sections/'+k+'.json';package_paths[p]=out/p
    for k,_,_ in LOBES:
        package_paths['components/'+k+'.10d']=lobes/'export'/(k+'.10d')
        for state in ('reference','inspiration'):
            f=k+'-'+state+'.10d';package_paths['inflation/'+f]=inflation/'export'/f
    for k in proofs:
        p=root/('native-topology-'+k+'.json');package_paths['verification/'+p.name]=p
    for name in ('airway-natural-patency.json','pleura-separated-signs.json'):
        p=signs_file if name=='pleura-separated-signs.json' else root/name
        assert p.is_file(),p
        package_paths['verification/'+name]=p
    for p in (active_manifest,attachment_report,inflation/'pose-geometry-receipt.json'):
        package_paths['verification/'+p.name]=p
    for name in ('author.py','lung_chart.py','bronchial_chart.py','bronchial_wall.py','hilar_chart.py','parietal_chart.py',
                 'semantics.py','sections.py','attachment.py','proof_measure.py','pleural_proof.py','pleural_sector.py','native_cap_replay.py','topology.py','crossings.py',
                 'release.py','inflation_state.py','regional_views.py','replay_active_composition.py','sampling_proof.py','whole_field_review.py','rig_review.py'):
        package_paths['authoring/'+name]=root/name
    for role,src in [('whole',whole),('arbor',arbor),('lobes',lobes),('inflation',inflation),('regional',regional),('hila',hila)]:
        package_paths['authoring/'+role+'.vibe']=src/'source.vibe'
    package_paths['authoring/cuts.vibe']=out.parent/'source.vibe'
    output_keys=[]; inputs=[]
    for key,filepath in package_paths.items():
        kind=filepath.suffix[1:] if filepath.suffix!='.py' else 'text'
        output_keys.append(f'{{key:{json.dumps(key)},kind:{json.dumps(kind)},input:{json.dumps(key)}}}')
        inputs.append((key,kind,filepath))
    bundle=semantic/(a.SLUG+'.hmc')
    export=a.produce(semantic,a.source([],output_keys),bundle.name,inputs)
    strict=semantic/'strict'/bundle.name
    if not strict.exists():
        a.native(strict.parent,['produce','--reopen',bundle,'--out',strict,'--export-dir',strict.parent/'export'],'strict.log')
    assert a.pin(bundle)['sha256']==a.pin(strict)['sha256']
    authenticated=authenticate_member_bytes(bundle,export,package_paths)
    assert authenticated==authenticate_member_bytes(strict,strict.parent/'export',package_paths)
    for item in composition.values():
        assert item['sha256']==authenticated[item['member']]
    crosscheck=semantic/'strict-member-verification.json'
    ensure(crosscheck,{'bundle':a.pin(bundle),'strict':a.pin(strict),'digests':authenticated,'activeCompositionVerified':True})
    from replay_active_composition import replay
    active_run=semantic/'active-assembly-replay'
    active_run.mkdir(exist_ok=True)
    composed=replay(bundle,export,active_run,export/'verification/active-native-composition.json')
    active_replay=active_run/'active-assembly-native-replay.json'
    model=export/(a.SLUG+'.10d')
    preview=semantic/'preview'
    if not preview.exists():a.native(semantic,['preview','--asset',model,'--out',preview,'--hmc',bundle,
                                              '--asset-key','outputs/'+model.name],'preview.log')
    check=semantic/'native-output-verification.json'
    if not check.exists():
        result=json.loads(a.native(semantic,['verify-outputs',export],'verify-outputs.log'))
        assert result['overall_technical_status']=='pass',result
        ensure(check,result)
    q=semantic/'native-model-validation.json'
    if not q.exists():ensure(q,check_model(semantic,model,graph,shape))
    refs=[a.pin(p) for p in (crosscheck,check,q,active_manifest,active_replay,attachment_report,
              semantic/'native-semantic-replay.json',root/'airway-natural-patency.json',signs_file,root/'whole-56-sampling-registration.json',root/'hilar-native-crossings.json',root/'whole-56-neutral-signed-replay.json',root/'native-rig-field-readback.json')]
    refs.extend(a.pin(path) for path in cap_files.values())
    views={label:a.pin(preview/(name+'-view-assumed.png')) for label,name in (
                                  ('front','front'),('side','side'),('threeQuarter','three-quarter'))}
    files={k:a.pin(p) for k,p in {'leaf':model,'field':model.with_suffix('.sdfb'),'bundle':bundle,
                     'elementVault':semantic/'element.q42','structureVault':semantic/(a.SLUG+'.q42')}.items()}
    row={'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':SCOPE,'openScope':OPEN_SCOPE,'mode':'repaired',
         'packageRoot':root.as_posix(),'files':files,'threeViews':views,'strictHmc':a.pin(strict),'reviewEvidence':refs}
    selection=root/'selection.json'
    a.save(selection,{'rows':[row]})
    claims=[a.pin(selection),*refs,*files.values(),*views.values(),a.pin(strict),a.pin(preview/'review-receipt.json'),*composed['threeNativeViews'],composed['nativeRenderedSourceReceipt']]
    claims.extend(a.pin(export/k) for k in package_paths)
    for k,(member,leaf) in compose.items():claims.append(a.pin(leaf))
    for k,d in descriptors.items():claims.extend([d['sourceLeaf'],d['sourceField'],d['nativeDescriptor']])
    target={}
    for name,(role,_) in SECTIONS.items():
        d=descriptors[name]; cap=caps[name]
        details=a.pin(cap_files[name])
        target[a.IRI+'#'+a.TARGETS[role]]={'mode':'anatomically-open' if role=='airway' else 'enclosed','member':d['members']['descriptor'],
           'sourceSha256':d['sourceLeaf']['sha256'],'genuineLumenTriangles':cap['compiledQualifiedTriangleCount'],
           'excludedBoundaryTriangles':cap['unqualifiedRendererEdgeTriangles'],'offTargetComponents':0,
           'planeRegistration':{'reference':CONTROLS['axial-pulmonary-hila-fissures'],'selected':d['planeABCD'],
                                'normalAngleDegrees':0.,'axialOffsetMetres':CONTROLS['axial-pulmonary-hila-fissures'][3]-d['planeABCD'][3]},
           'boundaryComparison':details,'artifacts':[details,a.pin(root/'airway-natural-patency.json' if role=='airway' else signs_file)]}
    plane_reviews={k:{'member':descriptors[k]['members']['descriptor'],
      'reason':'Exact orthogonal regional morphology control on the mounted source. Separate same-coordinate qualified lumen companions carry the named picks.'} for k in CONTROLS}
    flat={p['path']:{k:p[k] for k in ('path','sha256')} for p in claims}
    a.save(root/'producer-handoff.json',{'job':a.JOB,'assetId':a.IRI,'producer':a.PRODUCER,'scope':SCOPE,
        'openScope':OPEN_SCOPE,'memberKey':'outputs/'+model.name,'selection':a.pin(selection),
        'selectionSha256':a.pin(selection)['sha256'],'reopenMatch':True,'planeReviews':plane_reviews,
        'targetReviews':target,'artifacts':list(flat.values())})

if __name__=='__main__':
    release(sys.argv[1:])
