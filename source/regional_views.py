# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Source-registered teaching views of the hilar relationships and recess membranes."""
import json,sys
import author as a

def display(name,parts,title):
    encoded=[]
    for key,var,color in parts:
        encoded.append('{key:'+json.dumps(key)+',mesh:'+var+',color:'+json.dumps(color)+',shading:"flat"}')
    return a.inv(name,'manifold.sweep_assembly_profile','{title:'+json.dumps(title)+',parts:['+','.join(encoded)+']}')


def regional(run):
    outer=a.airway_mesh(tapered=True)
    vascular, vessels=a.vascular_meshes()
    outer+=vascular
    mix=[('bronchial-wall','airway',[.84,.69,.50,1.])]
    for key,var in vessels:
        mix.append((key,var,[.36,.54,.84,1.] if key.endswith('artery') else [.82,.36,.44,1.]))
    outer.append(display('hilar_display',mix,'Bilateral tracheobronchial arbor and registered arterial and venous hila'))
    outer+=a.sac_mesh('right')+a.sac_mesh('left')
    outer.append(display('pleural_display',[('right-pleural-recess','right_sac.mesh',[.48,.67,.85,1.]),('left-pleural-recess','left_sac.mesh',[.54,.79,.77,1.])],
                         'Paired pleural potential-space walls and separate basal costodiaphragmatic recesses'))
    outer+=a.lobes()
    context=[]
    for key,label,color in a.chart.LOBES:
        retained=key+'_posterior_context'
        outer.append(a.inv(retained,'manifold.bisect_plane','{mesh:'+key+',plane_origin:[0,0,-0.044],plane_normal:[0,0,1],clear_inner:false,clear_outer:true,fill_cap:false}'))
        context.append((label,retained,color))
    outer.append(display('cutaway_display',context+mix,'Registered posterior lung parenchyma with the bronchovascular hilum exposed'))
    out=[]
    for role in ('hilar','pleural','cutaway'):
        for ending,field in (('png','turntable_png'),('10d','container_10d')):
            out.append(f'{{key:"{role}-anatomical-view.{ending}",resource:{role}_display.{field}}}')
    a.produce(a.HERE/run,a.source(outer,out),'regional-views.hmc')

if __name__=='__main__':
    regional(sys.argv[1])
