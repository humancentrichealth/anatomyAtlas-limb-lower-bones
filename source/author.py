# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native Wave 59 Template A adaptation for the left lower-limb osseous column."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from math import cos,sin,exp,tau,pi
import json,runpy,sys

ROOT=Path(__file__).resolve().parent
BASE=Path("C:/github/synth/production")
GOLD=BASE/"anatomy-wave59/limb-ankle-subtalar-r2/author.py"
T=runpy.run_path(str(GOLD))
A=runpy.run_path(str(BASE/"anatomy-wave68/found-ledger-ids-r2/author.py"))
A["native"].__globals__["HERE"]=ROOT
N=A["native"]; W=A["write_json"]; TX=A["write_text"]; PIN=A["pin"]; RIGHTS=A["licensed"]
JOB="LIMB-LOWER-BONES"
PRODUCER="w73-p7-limb-lower-femur-tibia-fibula"
SLUG="female-left-articulated-femur-patella-tibia-and-fibula-crural-interosseous-column-skl2"
IRI="urn:qualia:anatomy:medical-atlas:limb:adult-reference:"+SLUG+":r2"
WALL=IRI+"#osseous-and-interosseous-membrane-tissue"
MED=IRI+"#femoral-tibial-medullary-diaphyseal-canal-lumen"
CRURAL=IRI+"#tibiofibular-crural-interosseous-space-lumen"
NEUTRAL=IRI+"#unassigned-signed-section-region"
READY=ROOT/"canonical"
LEAF=SLUG+".10d"; FIELD=SLUG+".sdfb"; HMC=SLUG+".hmc"
RIG=IRI+"#alignment-rig"

# Rows are station, mediolateral centre, anterior centre, ML radius and AP radius in mm.
FEMUR=[
 (468,0,4,22,22),(472,0,2,29,27),(480,0,1,34,30),(490,0,0,35,31),
 (502,1,-1,30,28),(518,2,-2,26,22),(541,3,-1,21,17),(565,5,0,16,13),
 (593,7,0,13,11),(630,9,0,13,11),(672,12,-1,13,11),(713,15,-3,13,11),
 (755,18,-3,14,12),(793,21,-2,14,13),(823,23,-2,16,14),(840,22,-3,19,16),
 (854,20,-3,22,18),(867,18,-4,25,19),(878,15,-4,30,20),(886,8,-3,36,20),
 (892,-6,-2,33,20),(898,-22,-1,24,21),(906,-28,0,21,21),(914,-30,0,21,21),
 (923,-30,0,17,18),(930,-30,0,11,12),(934,-30,0,3,3)]
TIBIA=[
 (33,-20,-1,5,5),(38,-18,-1,9,8),(46,-14,-2,13,12),(55,-9,-3,17,14),
 (68,-4,-3,19,15),(81,-2,-2,15,12),(103,-1,-2,11,10),(133,-1,-1,10,9),
 (165,-2,0,11,9),(198,-3,2,12,10),(229,-3,3,12,11),(260,-3,4,13,12),
 (290,-3,5,13,13),(324,-3,6,14,13),(353,-3,5,15,14),(373,-2,4,17,15),
 (390,-1,3,20,18),(406,0,2,25,21),(419,0,0,30,23),(430,0,-1,33,25),
 (438,0,-1,32,24),(444,0,-1,27,21),(447,0,-2,19,15)]
FIBULA=[
 (17,43,-9,3,4),(25,44,-9,6,7),(36,45,-9,8,9),(49,46,-8,8,8),(61,46,-6,7,6),
 (80,45,-4,6,5),(104,44,-1,5.5,5),(135,44,1,5.5,5),(168,45,1,5,4.5),
 (202,46,0,5,4.5),(235,46,-1,5,4.5),(269,46,-2,5,4.5),(300,46,-3,5.5,5),
 (332,45,-4,5.5,5),(351,44,-5,6,5),(376,43,-6,6,6),(393,43,-7,7.5,8),
 (404,42,-8,9,9),(412,42,-8,8,8),(419,42,-8,6,6),(424,42,-8,2.5,3)]
PATELLA=[
 (453,0,33,2.5,2),(457,0,35,7.5,4),(463,0,38,13,6),(472,1,40,17,8),
 (482,1,42,19,9),(493,0,42,18,8),(501,-1,40,14,6),(506,-1,39,8,4),
 (509,-1,39,3,2)]
FEMORAL_BORE=[(537,3,-.8,3,3),(553,4,0,7,6),(570,5,0,9,7),(602,8,0,9,7),
 (647,10,-.3,9,8),(692,13,-2,9,8),(735,16,-3,9,8),(777,20,-2.5,9,8),
 (810,22,-2,9,8),(831,23,-2,7,6),(844,22,-2,3,3)]
TIBIAL_BORE=[(78,-2,-2,3,3),(98,-1,-2,6,5),(125,-1,-1,6,5),(164,-2,0,7,6),
 (200,-3,2,8,6),(240,-3,3.5,8,7),(279,-3,4.7,8,7),(318,-3,5.4,9,7),
 (351,-3,5,9,8),(378,-2,4,10,8),(397,-1,3,8,6),(409,0,2,3,3)]
PROFILES={"femur":FEMUR,"tibia":TIBIA,"fibula":FIBULA,"patella":PATELLA,
          "femoral_bore":FEMORAL_BORE,"tibial_bore":TIBIAL_BORE}

def g(x,s): return exp(-(x/s)**2)
def lerp_row(table,y):
    for a,b in zip(table,table[1:]):
        if a[0]<=y<=b[0]:
            k=(y-a[0])/(b[0]-a[0])
            return tuple(x+k*(z-x) for x,z in zip(a[1:],b[1:]))
    raise ValueError(y)

def profile_rings(name):
    rows=PROFILES[name]
    rings=[]
    for y,cx,cz,rx,rz in rows:
        ring=[]
        for i in range(56):
            angle=tau*i/56
            u,v=cos(angle),sin(angle)
            rad=1
            dy=0
            if name=="femur":
                rad+=(.12*cos(3*angle+.26)+.05*sin(2*angle))*g(y-495,34)
                # Posterior central notch rises above both posteromedial/posterolateral condyles.
                dy+=19*g(y-469,22)*g(u,.34)*max(0,-v)**6
                # Posterior shaft linea aspera and posteromedial lesser-trochanter relief.
                rad+=.25*g(u,.20)*max(0,-v)**8*g(y-699,119)
                rad+=.25*g(u+.72,.28)*max(0,-v)*g(y-843,23)
            elif name=="tibia":
                rad+=.13*cos(3*angle-1.57)*g(y-205,151)
                rad+=.25*g(u,.24)*max(0,v)**7*g(y-266,110)
                rad+=.44*g(u,.35)*max(0,v)**5*g(y-392,22)
                dy+=2.6*g(y-444,10)*g(u,.27)*g(v+.22,.8)
            elif name=="fibula":
                rad+=.16*cos(3*angle+.67)*g(y-219,178)
                rad+=.13*max(0,-u)*g(y-51,23)
            elif name=="patella":
                rad+=.18*g(u-.10,.26)*max(0,-v)**5*g(y-482,16)
            shift_y=-10 if name in ("femur","femoral_bore","patella") else 0
            shift_z=6 if name=="patella" else 0
            ring.append([(cx+rx*u*rad)/1000,(y+dy+shift_y)/1000,(cz+rz*v*rad+shift_z)/1000])
        rings.append(ring)
    return rings

def membrane():
    # The finite sheet lies along the facing interosseous borders. The proximal opening is genuine and open along Z.
    xi,yi=27.1,381.0
    xmin_y, xmax_y=69,400
    inner=[]; outer=[]
    for i in range(96):
        t=tau*i/96
        ux,uy=cos(t),sin(t)
        y=yi+(xmax_y-yi if uy>=0 else yi-xmin_y)*uy
        tx,tz,tr,td=lerp_row(TIBIA,y)
        fx,fz,fr,fd=lerp_row(FIBULA,y)
        left=tx+tr+1.1
        right=fx-fr-1.1
        mid=(left+right)/2
        # Interosseous fibrous sheet tapers at both ends and approaches both attachment crests in the middle.
        x=mid+(right-left)*ux/2
        zo=-.4-.012*(y-300)+1.2*ux
        outer.append((x,y,zo))
        inner.append((xi+5.2*ux,yi+9.5*uy,-.4+.55*ux))
    rings=[]
    for samples,offset in ((inner,3.5),(outer,2.7),(outer,-2.7),(inner,-3.5),(inner,3.5)):
        rings.append([[x/1000,y/1000,(z+offset)/1000] for x,y,z in samples])
    return rings

def invoke(var,op,src):
    return f'let {var}=capability.invoke("hypermedia.{op}",{src});'

def loft(var,rings,caps=True):
    if caps:
        return T["loft_block"](var,T["vibe_sections"](rings),"linear")
    points=json.dumps(rings,separators=(",",":"))
    return invoke(var,"manifold.loft",f'{{sections:{points},interpolation:"linear",samples:2,caps:false}}')

def group(var,parts):
    return invoke(var,"manifold.sweep_assembly_profile",'{title:"'+var+'",parts:['+
                  ",".join(f'{{key:"{name}",mesh:{name}}}' for name in parts)+"]}")

def model():
    rows=[loft(k,profile_rings(k)) for k in PROFILES]
    rows.append(loft("interosseous_membrane",membrane(),False))
    rows.append(T["difference_block"]("femur_wall","femur","femoral_bore"))
    rows.append(T["difference_block"]("tibia_wall","tibia","tibial_bore"))
    rows.append(group("column",["femur_wall","patella","tibia_wall","fibula","interosseous_membrane"]))
    return rows

PICKS={
 "coronal-femoro-tibio-fibular-column-offset-medullary":("medullary",[0,0,1,-.0045]),
 "axial-crural-tibia-fibula-offset-coronal-membrane-window":("crural",[0,0,1,.0004])
}
EXACT={
 "coronal-femoro-tibio-fibular-column":[0,0,1,0],
 "sagittal-patellofemoral-intercondylar":[1,0,0,0],
 "axial-crural-tibia-fibula":[0,1,0,-.381]
}
RIG_ROWS=[
 ("alignment-rig",None,(0,.450,0)),("femur","alignment-rig",(-.030,.914,0)),
 ("tibia","femur",(0,.439,0)),("patella","femur",(0,.483,.039)),("fibula","tibia",(.042,.411,-.008)),
 ("interosseous-membrane","tibia",(.0271,.381,-.0004)),
 ("femoral-head","femur",(-.030,.914,0)),("femoral-neck","femur",(-.012,.894,0)),
 ("greater-trochanter","femur",(.044,.875,-.003)),("lesser-trochanter","femur",(.006,.843,-.013)),
 ("linea-aspera","femur",(.014,.699,-.017)),("femoral-condyles","femur",(0,.482,-.013)),
 ("intercondylar-notch","femur",(0,.486,-.025)),("tibial-plateau","tibia",(0,.444,0)),
 ("tibial-tuberosity","tibia",(0,.392,.029)),("tibial-anterior-crest","tibia",(-.003,.266,.019)),
 ("medial-malleolus","tibia",(-.020,.039,0)),("fibular-head","fibula",(.042,.407,-.008)),
 ("fibular-shaft","fibula",(.046,.228,-.001)),("lateral-malleolus","fibula",(.045,.037,-.009)),
 (MED.split("#")[1],"alignment-rig",(.012,.681,-.002)),(CRURAL.split("#")[1],"interosseous-membrane",(.0271,.381,-.0004))]

def rig(source="sealed.asset"):
    rows=[]; index={}
    for name,parent,point in RIG_ROWS:
        p=f",parent:{index[parent]}" if parent is not None else ""
        index[name]=len(rows)
        physical=',cortical_bmd_mg_cm3:1150.0,trabecular_bv_tv:0.18' if name in ("femur","tibia","fibula","patella") else ""
        rows.append('{iri:"'+IRI+"#"+name+'"'+p+physical+
                    ',swing_twist_rad:[0,0,0,0],solver_regime:0,epistemic_tier:6,observation_method:0,confidence_q8:146,flags:0,provenance_assertion_idx:0}')
    return invoke("rigged","kinetics.compile_skl2_rig","{source:"+source+",joints:["+",".join(rows)+"]}")

def source(stage):
    outputs={}
    if stage=="crural":
        rows=[loft("interosseous_membrane",membrane(),False)]
        rows.append(invoke("proximal_window","manifold.bisect_plane",'{mesh:interosseous_membrane,plane_origin:[0,0.328,0],plane_normal:[0,1,0],clear_inner:true,clear_outer:false,fill_cap:true}'))
        A["seal_mesh"](rows,"sealed","proximal_window",IRI+"#same-chart-interosseous-membrane",WALL,CRURAL,48,[[.013,.359,-.006],[.040,.398,.006]])
        outputs={"crural-membrane.10d":"sealed.asset","crural-membrane.sdfb":"sealed.field"}
    elif stage in ("femoral-local","tibial-local"):
        bone,bore=("femur","femoral_bore") if stage=="femoral-local" else ("tibia","tibial_bore")
        rows=[loft(bone,profile_rings(bone)),loft(bore,profile_rings(bore)),T["difference_block"]("cortex",bone,bore)]
        bounds=(-.006,.551,-.015,.033,.808,.011) if stage=="femoral-local" else (-.014,.105,-.012,.012,.388,.015)
        A["seal_mesh"](rows,"sealed","cortex",IRI+"#"+stage,WALL,MED,48,[list(bounds[:3]),list(bounds[3:])])
        outputs={stage+".10d":"sealed.asset",stage+".sdfb":"sealed.field"}
    elif stage=="knee-detail":
        rows=[loft("distal_femoral_chart",profile_rings("femur")[:8]),
              loft("proximal_tibial_chart",profile_rings("tibia")[-7:]),
              loft("patella",profile_rings("patella")),group("knee_detail",["distal_femoral_chart","proximal_tibial_chart","patella"])]
        rows.append(invoke("detail","manifold.compile_10d",'{mesh:knee_detail.mesh,entity_iri:"'+IRI+'#registered-knee-detail"}'))
        outputs={"registered-knee-detail.10d":"detail"}
    else:
        rows=model()
        if stage=="witness":
            rows.append(invoke("witness","manifold.compile_10d",'{mesh:column.mesh,entity_iri:"'+IRI+'"}'))
            outputs={"geometry-witness.10d":"witness"}
        else:
            main=stage=="medullary"
            A["seal_mesh"](rows,"sealed","column.mesh",IRI if main else IRI+"#tissue-control",WALL,MED if main else NEUTRAL,56 if main else 48)
            if main:
                rows.append(rig())
                outputs={LEAF:"rigged.container_10d",FIELD:"sealed.field"}
            else:
                outputs={"tissue-control.10d":"sealed.asset","tissue-control.sdfb":"sealed.field"}
    preamble=['// Copyright (c) 2026 Timothy Charles Holborn',
              '// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/',
              'requires [capability("capability.invoke")];']
    return A["run_native_source"](ROOT/"release-native"/stage,A["file_bank"](preamble+rows,outputs))

def cuts():
    rows=['// Copyright (c) 2026 Timothy Charles Holborn','// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/',
          'requires [capability("capability.invoke")];']
    outputs={}; inputs=[]
    sources={"medullary":ROOT/"release-native/medullary/export"/LEAF,
             "crural":ROOT/"release-native/crural/export/crural-membrane.10d",
             "diagnostic":ROOT/"release-native/diagnostic/export/tissue-control.10d"}
    for stage,path in sources.items():inputs.append(("read-"+stage,"10d",path))
    for i,(name,(stage,plane)) in enumerate([*PICKS.items(),*((n,("diagnostic",p)) for n,p in EXACT.items())]):
        var="cut_"+str(i)
        A["cut"](rows,var,json.dumps("read-"+stage),plane)
        outputs[("sections/" if name in PICKS else "diagnostics/")+name+".json"]=var+".descriptor"
    return A["run_native_source"](ROOT/"release-native/sections",A["file_bank"](rows,outputs),inputs)

if __name__=="__main__":
    if sys.argv[1:]==["--cuts"]:print(cuts(),flush=True)
    else:
        with ThreadPoolExecutor(max_workers=4) as pool:
            for value in pool.map(source,sys.argv[1:] or ["witness","medullary","crural","diagnostic"]):
                print(value,flush=True)
