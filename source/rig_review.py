# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Validate physical sections and parented IRI ids in the selected lung tape."""
from struct import unpack_from
import re
import author as a
from topology import inspect_leaf

def section(leaf,kind):
    raw=leaf.read_bytes()
    table,count=unpack_from('<II',raw,56)
    for at in range(table,table+24*count,24):
        if raw[at]==kind:
            start,size=unpack_from('<II',raw,at+4)
            return raw[start:start+size]
    raise ValueError(kind)

def stable_hash(iri):
    h=0xcbf29ce484222325
    for v in iri.encode('utf8'):
        h=((h^v)*0x100000001b3)&((1<<64)-1)
    return h&((1<<60)-1)

def review(leaf):
    native=inspect_leaf(leaf)
    assert native['meshTriangles']>=6000 and all(native[k] for k in ('hasHolo','hasCbld','hasSkl2','hasSdfb'))
    assert section(leaf,24)==leaf.with_suffix('.sdfb').read_bytes()
    authored=a.rig('source').split('joints:[',1)[1]
    objects=re.findall(r'\{[^{}]+\}',authored)
    rig=section(leaf,16)
    assert rig[:4]==b'SKL2' and unpack_from('<H',rig,4)[0]==2
    assert len(objects)==unpack_from('<H',rig,8)[0]
    lexical=section(leaf,8)
    joints=[]
    for i,item in enumerate(objects):
        iri=re.search(r'iri:"([^"]+)"',item)[1]
        entry=re.search(r'parent:(\d+)',item)
        parent=int(entry[1]) if entry else 65535
        key,actual=unpack_from('<QH',rig,32+64*i)
        assert (key,actual)==(stable_hash(iri),parent) and iri.encode('utf8') in lexical
        joints.append({'index':i,'iri':iri,'parent':parent})
    picked={a.IRI+'#'+name for name in a.TARGETS.values()}
    assert picked.issubset(j['iri'] for j in joints)
    return {'nativeLeaf':a.pin(leaf),'nativeFieldMatchesSidecar':True,'nativeGeometry':native,
            'joints':joints,'namedPhysicalTargetNodes':sorted(picked),
            'inflationGeometryCheck':a.pin(a.HERE/'native-inflation-a/pose-geometry-receipt.json')}

if __name__=='__main__':
    leaf=a.HERE/'native-whole-sac-b/export'/(a.SLUG+'.10d')
    a.save(a.HERE/'native-rig-field-readback.json',review(leaf))
