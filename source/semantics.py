# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native N3, SHACL, ShEx and matched semantic vaults for bilateral lung anatomy."""
import json
from pathlib import Path
import author as a
from bronchial_chart import PARENT,SEGMENTS,centre,TREE
from lung_chart import LOBES
from hilar_chart import VESSELS

FMA='http://purl.org/sig/ont/fma/fma'
UB='http://purl.obolibrary.org/obo/UBERON_'
LIT=lambda x:json.dumps(x,ensure_ascii=False)
PREFIX=f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
@prefix a: <{a.NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
"""
REFS=(('https://pubmed.ncbi.nlm.nih.gov/6606964/','CT observer cohort reference for bronchopulmonary segment boundaries'),
      ('https://pmc.ncbi.nlm.nih.gov/articles/PMC9011284/','Primary CT angiography/bronchography variation study for the left upper lobe'),
      ('https://pubmed.ncbi.nlm.nih.gov/16240427/','Primary volunteer ultrasound observations of gravity-dependent pleural liquid'))


def part(name):
    return '<'+a.IRI+'#'+name+'>'

def text(path,s):
    if path.exists():
        assert path.read_text(encoding='utf8')==s
    else:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('x',encoding='utf8',newline='\n') as f:f.write(s)
    return path

def ask(folder,vault,query,tag):
    cmd=['sparql','--vault',vault,'--query',query,'--format','json','--limit',512]
    out=folder/(tag+'.log')
    read=out.read_text(encoding='utf-8') if out.exists() else a.native(folder,cmd,out.name)
    return json.JSONDecoder().raw_decode(read.lstrip())[0]['bindings']


def author_semantics(folder,descriptors,scales,composition=None):
    full='<'+a.IRI+'>'; expected={a.IRI+'#'+t for t in a.TARGETS.values()}
    facts=[f'{full} a a:BilateralPulmonaryReference ; dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> ; skos:relatedMatch <{FMA}7195>, <{UB}0002048> .']
    for url,label in REFS:
        facts.append(f'{full} dct:source <{url}> . <{url}> rdfs:label {LIT(label)} .')
    for side in ('right','left'):
        facts.append(f'{part(side+"-hemithorax")} a a:RegisteredHemithorax ; a:partOf {full} .')
        target=part(a.TARGETS[side])
        vp,pp=part(side+'-visceral-pleura'),part(side+'-parietal-pleura')
        facts.append(f'{target} a a:PleuralLiquidPotentialSpace ; a:boundedBy {vp}, {pp} ; a:recess {part(side+"-costodiaphragmatic-recess")} ; a:side "{side}" .')
        facts.extend(f'{uri} a a:SerosalMembrane ; a:partOf {part(side+"-hemithorax")} .' for uri in (vp,pp))
    facts.append(f'{part(a.TARGETS["airway"])} a a:PatentAirwayLumen ; a:opening {part("tracheal-inlet")} ; a:opensToDistalSegmentalContinuations true .')
    for t in a.TARGETS.values():
        facts.append(f'{full} a:namedTarget {part(t)} .')
    for key,label,_ in LOBES:
        side=key.split('_')[0]
        facts.append(f'{part(label)} a a:PulmonaryLobe ; a:partOf {part(side+"-hemithorax")} .')
    for edge,parent in PARENT.items():
        facts.append(f'{part(edge+"-bronchial-registration")} a a:BronchialConduit ; a:branchOf {part(parent+"-bronchial-registration")} .')
    for code,(lobe,label) in SEGMENTS.items():
        uri=part(code+'-segmental-territory'); landmark=LIT(label); xyz=LIT(json.dumps(centre(code)))
        facts.append(f'{full} a:hasDeclaredSegment {uri} . {uri} a a:BronchopulmonarySegment ; rdfs:label {landmark} ; a:partOf {part(lobe+"-lobe")} ; a:bronchialSupply {part(code+"-bronchial-registration")} ; a:distalAnchorMetres {xyz} .')
    for key in VESSELS:
        kind='PulmonaryArtery' if key.endswith('artery') else 'PulmonaryVein'
        facts.append(f'{part(key)} a a:{kind} ; a:partOf {part(key.split("-")[0]+"-pulmonary-hilum")} .')
    for name,value in descriptors.items():
        facts.append(f'{part(name)} a a:NativeSection ; a:sourceSha256 {LIT(value["sourceLeaf"]["sha256"])} ; a:hmcDescriptorKey {LIT(value["members"]["descriptor"])} .')
    for name,value in scales.items():
        if isinstance(value,(int,float)):
            facts.append(f'{full} a:{name} {value} .')
    if composition:
        assembly=part('active-bronchovascular-assembly')
        facts.append(f'{full} a:activeNativeAssembly {assembly} . {assembly} a a:RuntimeResolvableNativeComposition ; a:coordinateUnit "metre" .')
        for key,entry in composition.items():
            member=part(key+'-active-member')
            if key.endswith('-view'):
                facts.append(f'{assembly} a:hasDisplayChoice {member} .')
            if key=='registered-exposed-parenchyma-view':
                facts.append(f'{full} a:recommendedInteriorDisplay {member} .')
            facts.append(f'{assembly} a:activeReleaseConstituent {member} . {member} a a:RegisteredNativeConstituent ; a:hmcMemberKey {LIT(entry["member"])} ; a:sourceSha256 {LIT(entry["sha256"])} ; a:localXYZMetres "[0,0,0]" ; a:rigidQuaternionXYZW "[0,0,0,1]" .')
    graph=PREFIX+'\n'.join(facts)+'\n'
    src=text(folder/'element.n3',graph)
    shap=PREFIX+f"""@prefix sh: <http://www.w3.org/ns/shacl#> .
a:CompletePulmonaryReference a sh:NodeShape ; sh:targetNode {full} ; sh:property a:NamedSpaces , a:SegmentMembership .
a:NamedSpaces a sh:PropertyShape ; sh:path a:namedTarget ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
a:SegmentMembership a sh:PropertyShape ; sh:path a:hasDeclaredSegment ; sh:minCount 18 ; sh:maxCount 18 ; sh:nodeKind sh:IRI .
"""
    text(folder/'element.shacl.ttl',shap)
    text(folder/'element.shex',f'''# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
PREFIX a: <{a.NS}>
<a:CompletePulmonaryReference> {{ a:namedTarget IRI{{3}} ; a:hasDeclaredSegment IRI{{18}} }}
''')
    text(folder/'element.rules.n3',PREFIX+'{ ?segment a:partOf ?lobe . ?lobe a:partOf ?hemi . } => { ?segment a:withinHemithorax ?hemi . } .\n')
    text(folder/'authorship.n3',PREFIX+f'{full} dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> .\n')
    layers=['Native fields and signed airway and pleural interfaces','Parented pulmonary and lobar motion chart','Prescribed gross ventilation pose','Secretions and chemistry outside scope','Gross lobar parenchyma and registered serosa','Representative adult teaching reference','L6QuantumPhysics']
    lines=[f'# {a.COPYRIGHT}',f'# {a.LICENSE} {a.LICENSE_IRI}','schema: yaml-ld-q42/v2','id: '+LIT(a.IRI),'strata:']
    for k,name in enumerate(layers):
        lines.append(f'  {"L"+str(k) if k<6 else "L6QuantumPhysics"}: {LIT(name)}')
    text(folder/'manifest.q42.yaml','\n'.join(lines)+'\n')
    native={}
    for stem in ('element',a.SLUG):
        vault=folder/(stem+'.q42')
        if not vault.exists():a.native(folder,['compile','--source',src,'--out',vault,'--format','n3'],stem+'-compile.log')
        acts=ask(folder,vault,f'SELECT ?x WHERE {{ {full} <{a.NS}namedTarget> ?x }}',stem+'-targets')
        sg=ask(folder,vault,f'SELECT ?x ?p WHERE {{ {full} <{a.NS}hasDeclaredSegment> ?x . ?x <{a.NS}partOf> ?p }}',stem+'-segments')
        assert len(acts)==3 and {v['?x'] for v in acts}==expected
        assert len(sg)==18 and {v['?x']:v['?p'] for v in sg}=={a.IRI+'#'+k+'-segmental-territory':a.IRI+'#'+v[0]+'-lobe' for k,v in SEGMENTS.items()}
        if composition:
            values=ask(folder,vault,f'SELECT ?key ?hash WHERE {{ {full} <{a.NS}activeNativeAssembly> ?assembly . ?assembly <{a.NS}activeReleaseConstituent> ?member . ?member <{a.NS}hmcMemberKey> ?key . ?member <{a.NS}sourceSha256> ?hash }}',stem+'-active-components')
            assert {r['?key']:r['?hash'] for r in values}=={v['member']:v['sha256'] for v in composition.values()}
        else:
            values=[]
        native[stem]={'activeCompositionReadback':values,'vault':a.pin(vault),'activeNamedCavityIris':acts,'nativeSegmentPartonomy':sg}
    native['sourceOntology']={}
    for vocab,path,uri in [('FMA','FMA/fma.q42',FMA+'7195'),('UBERON','uberon/uberon.q42',UB+'0002048')]:
        source=Path('C:/github/ontology/biomedical')/path
        values=ask(folder,source,f'SELECT ?label WHERE {{ <{uri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}',vocab+'-lung')
        assert any(x['?label'].split('@',1)[0].lower()=='lung' for x in values),(vocab,uri,values)
        native['sourceOntology'][vocab]={'uri':uri,'labelReadback':values}
    p=folder/'native-semantic-replay.json'
    if not p.exists():a.save(p,native)
    return graph,shap
