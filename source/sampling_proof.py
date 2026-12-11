# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Verify the native whole sampling optic against the unchanged exact lung surfaces."""
from math import hypot
from pathlib import Path
import sys
import author as a
from topology import decode_geometry,sha_mesh
from pleural_sector import transverse_edges

PLANES={'coronal':(2,-.022),'axial-hila':(1,.052),'right-sagittal':(0,-.092),'axial-costodiaphragmatic':(1,-.100)}

def chart_edges(mesh,axis,level):
    others=[k for k in range(3) if k!=axis]
    vertices,faces=mesh
    transposed=[(p[others[0]],p[axis],p[others[1]]) for p in vertices]
    return transverse_edges((transposed,faces),level)

def distance(point,segment):
    a,b=segment
    vx,vy=b[0]-a[0],b[1]-a[1]
    wx,wy=point[0]-a[0],point[1]-a[1]
    frac=max(0.,min(1.,(vx*wx+vy*wy)/(vx*vx+vy*vy)))
    return hypot(wx-frac*vx,wy-frac*vy)

def report(full,probe,optic):
    assert sha_mesh(full)==sha_mesh(probe),"Native high-detail primary geometry changed during field sampling"
    fine=decode_geometry(full)
    sampled=decode_geometry(optic)
    checks={}
    for name,(axis,level) in PLANES.items():
        before=chart_edges(fine,axis,level);after=chart_edges(sampled,axis,level)
        def distances(one,other):
            return sorted(min(distance(p,line) for line in other) for edge in one for p in edge)
        differences=distances(before,after)+distances(after,before)
        differences.sort()
        checks[name]={'exactPlaneAxis':axis,'exactPlaneCoordinateMetres':level,
                      'fullNativeTriangleIntersectionEdges':len(before),'samplingOpticEdges':len(after),
                      'maximumBidirectionalMeshContourDeviationMm':differences[-1]*1000,
                      'p95BidirectionalMeshContourDeviationMm':differences[round((len(differences)-1)*.95)]*1000}
        assert checks[name]['maximumBidirectionalMeshContourDeviationMm']<3.5,(name,checks[name])
    return {'fullPrimary':a.pin(full),'sameGeometryNativeMountedProbe':a.pin(probe),
            'samplingOptic':a.pin(optic),'exactMeshSectionSha256':sha_mesh(full),
            'sampledTriangles':len(sampled[1]),'fullTriangles':len(fine[1]),'registeredPhysicalContours':checks,
            'scope':'Native 56 whole-lung sampling uses the same low-frequency registered anatomy and ring elevations with coarser angular tessellation. It preserves the exact full-resolution .10d triangle section as its base. Local paired-membrane sections and signed routes use independently registered dedicated fields.'}

if __name__=='__main__':
    full,probe,optic=map(Path,sys.argv[1:4])
    a.save(a.HERE/'whole-56-sampling-registration.json',report(full,probe,optic))
