# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact anatomical controls and separately registered native cavity sections."""
import json
import author as a

CONTROLS={
 'coronal-bilateral-lobes-bronchial-tree':[0.,0.,1.,.022],
 'axial-pulmonary-hila-fissures':[0.,1.,0.,-.052],
 'sagittal-right-three-lobes-pleura':[1.,0.,0.,.092]}
SECTIONS={
 'axial-superior-offset-registered-tracheal-lumen':('airway',[0.,1.,0.,-.127]),
 'axial-inferior-offset-right-registered-costodiaphragmatic-cavity':('right',[0.,1.,0.,.100]),
 'axial-inferior-offset-left-registered-costodiaphragmatic-cavity':('left',[0.,1.,0.,.100])}

def pack_sections(folder,leaves,only_local=False):
    rows=[]; outputs=[]
    definitions={**({k:('whole',plane) for k,plane in CONTROLS.items()} if not only_local else {}),**SECTIONS}
    for i,(name,(scope,plane)) in enumerate(definitions.items()):
        key='sections/'+name+'.json'
        rows.append(a.inv(f'p{i}','manifold.configure_interactive_cutaway',
                    '{source:'+json.dumps(scope)+',plane_abcd:'+json.dumps(plane)+'}'))
        outputs.append(f'{{key:"{key}",resource:p{i}.descriptor}}')
    expected={role for role,_ in definitions.values()}
    return a.produce(folder,a.source(rows,outputs),'native-sections.hmc',
                     [(role,'10d',leaves[role]) for role in sorted(expected)])

def read_sections(directory,leaves,only_local=False):
    definitions={**({k:('whole',plane) for k,plane in CONTROLS.items()} if not only_local else {}),**SECTIONS}
    data={}
    for name,(role,plane) in definitions.items():
        member='sections/'+name+'.json'; path=directory/member
        native=json.loads(path.read_bytes())
        assert native['source_sha256']==a.pin(leaves[role])['sha256']
        caps=native['lumen_triangles'];wall=native['cut_wall_triangles']
        labels={str(g['surface_region']):g['iri'] for g in native['pick_groups']}
        if role in a.TARGETS:
            assert labels.get('2',None)==a.IRI+'#'+a.TARGETS[role],(role,labels,caps)
        data[name]={'role':role,'nativeDescriptor':a.pin(path),'sourceLeaf':a.pin(leaves[role]),'sourceField':a.pin(leaves[role].with_suffix('.sdfb')),
                    'members':{'descriptor':'outputs/'+member},'planeABCD':plane,'rawRegion1Triangles':wall,
                    'rawRegion2Triangles':caps,'pickIris':labels}
        print(name,wall,caps,flush=True)
    return data


if __name__=='__main__':
    import sys
    output=a.HERE/sys.argv[1]
    sources={s:a.HERE/p/'export'/(s+'.10d') for s,p in zip(('airway','right','left'),sys.argv[2:5])}
    out=pack_sections(output,sources,True)
    a.save(output/'native-cut-counts.json',read_sections(out,sources,True))
