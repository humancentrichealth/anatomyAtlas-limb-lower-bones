# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Audit physical lower-limb surfaces, source-registered sections and strict native delivery."""
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from math import atan2,degrees,dist,acos,sqrt
from pathlib import Path
import json,os,runpy,struct,subprocess,sys,time
import author as a
import semantics as s

F=a.READY
R=a.ROOT/"release-native"
A=a.A
SYN=A["SYNTH"]
KEEP_TYPED_RIG=()
PRIMARY=R/"medullary/export"/a.LEAF
FIELD=R/"medullary/export"/a.FIELD
CONTROL=R/"diagnostic/export/tissue-control.10d"
MEM=R/"crural/export/crural-membrane.10d"
MEMFIELD=MEM.with_suffix(".sdfb")
KNEE=R/"knee-detail/export/registered-knee-detail.10d"
CUT=R/"sections/export"
FULL_BODY=a.ROOT/"witness-review"
OLD=runpy.run_path(str(a.BASE/"anatomy-wave67/adult-frames-crosswalk-r2/author.py"))
CAP=runpy.run_path(str(a.BASE/"anatomy-wave71/atlas-coverage-matrix-r2/supervisor/inspect-native-caps.py"))
PREV=Path(s.PRIORS)
ANCESTOR_FILES={r["job"]:r for r in json.loads(PREV.read_text(encoding="utf-8-sig"))["jobs"]}[a.JOB]["files"]

def read(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def prop(p,k):return A["section_bytes"](p,k)
def named(n):return a.IRI+"#"+n
def qhash(s):
    result=0xcbf29ce484222325
    for byte in s.encode():result=((result^byte)*0x100000001b3)&0xffffffffffffffff
    return (result&0x0fffffffffffffff).to_bytes(8,"little")

def rig_proof(p):
    b=prop(p,16); cbld=prop(p,8)
    ver,_,count=struct.unpack_from("<HHH",b,4)
    assert b[:4]==b"SKL2" and ver==2 and count==len(a.RIG_ROWS)
    table={k:i for i,(k,_,_) in enumerate(a.RIG_ROWS)}
    rows=[]
    for node,parent,_ in a.RIG_ROWS:
        iri=named(node)
        positions=[i for i in range(32,len(b)-7) if b[i:i+8]==qhash(iri)]
        assert len(positions)==1 and iri.encode() in cbld
        parent_index=struct.unpack_from("<H",b,positions[0]+8)[0]
        assert parent_index==table.get(parent,65535),(node,parent_index)
        rows.append({"nodeIri":iri,"parentIri":named(parent) if parent else None,"parentIndex":parent_index})
    return rows

def triangles(p):
    points,faces,low,high=A["mesh_sections"](p)
    xyz=[tuple(lo+(hi-lo)*v/65535 for lo,hi,v in zip(low,high,p)) for p in points]
    return xyz,faces

def cross(p,q):
    return p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]

def components(path):
    points,faces=triangles(path)
    unique={x:i for i,x in enumerate(points)}
    faces=[tuple(unique[points[i]] for i in f) for f in faces]
    edge_counts=Counter()
    balance=Counter()
    adj=defaultdict(set)
    tri_by_vertex=defaultdict(list)
    for i,f in enumerate(faces):
        for v in f:tri_by_vertex[v].append(i)
        for u,v in zip(f,f[1:]+f[:1]):
            edge=tuple(sorted((u,v)))
            edge_counts[edge]+=1
            balance[edge]+=1 if u<v else -1
            adj[u].add(v); adj[v].add(u)
    assert all(v==2 for v in edge_counts.values()) and not any(balance.values())
    pending=set(adj)
    groups={}
    while pending:
        todo=[pending.pop()]; nodes=set(todo)
        for vertex in todo:
            for next in adj[vertex]&pending:
                pending.remove(next);nodes.add(next);todo.append(next)
        ids=set(i for v in nodes for i in tri_by_vertex[v])
        coords=[points[i] for i in nodes]
        lo=[min(p[k] for p in coords) for k in range(3)]
        hi=[max(p[k] for p in coords) for k in range(3)]
        volume=0
        for i in ids:
            u,v,w=[points[j] for j in faces[i]]
            volume+=sum(x*y for x,y in zip(u,cross(v,w)))/6
        face_count=len(ids);v_count=len(nodes);e_count=3*face_count//2
        chi=v_count-e_count+face_count
        if chi==0:k="membrane"
        elif volume<0:k="femoral-bore" if hi[1]>.5 else "tibial-bore"
        elif hi[1]>.7:k="femur"
        elif lo[1]>.40:k="patella"
        elif lo[0]>.025:k="fibula"
        else:k="tibia"
        assert k not in groups,(k,lo,hi,volume)
        groups[k]={"vertices":v_count,"triangles":face_count,"eulerCharacteristic":chi,
                   "boundsM":[lo,hi],"signedVolumeMm3":volume*1e9,"points":coords}
    assert set(groups)=={"femur","patella","tibia","fibula","membrane","femoral-bore","tibial-bore"},groups.keys()
    return groups

def closest(a0,b0):
    distance,u,v=min((dist(u,v),u,v) for u in a0 for v in b0)
    return {"minimumSampledMm":distance*1000,"firstSurfacePointM":u,"secondSurfacePointM":v,
            "firstSampleCount":len(a0),"secondSampleCount":len(b0),
            "interpretation":"Mutual minimum of sampled native points on both facing surfaces."}

def ray_contour(p,plane):
    return A["cut_contours"](A["mesh_surface"](p),plane)

def distal_femoral_surface(faces,x,z):
    hits=[]
    for u,v,w in faces:
        base_x,_,base_z=u
        a0=v[0]-base_x;b0=w[0]-base_x
        a1=v[2]-base_z;b1=w[2]-base_z
        det=a0*b1-a1*b0
        if abs(det)<1e-12:continue
        u0=((x-base_x)*b1-(z-base_z)*b0)/det
        v0=(a0*(z-base_z)-a1*(x-base_x))/det
        if u0>=0 and v0>=0 and u0+v0<=1:
            y=u[1]+u0*(v[1]-u[1])+v0*(w[1]-u[1])
            if .455<y<.520:hits.append(y)
    return min(hits) if hits else None

def physical(groups,path=PRIMARY):
    femur=groups["femur"]["points"]; tib=groups["tibia"]["points"]; pat=groups["patella"]["points"]
    fib=groups["fibula"]["points"]; mem=groups["membrane"]["points"]
    knee={}
    for label,test in {"medial":lambda x:x<-.003,"lateral":lambda x:x>.003,"overall":lambda x:True}.items():
        knee[label]=closest([p for p in femur if p[1]<.490 and test(p[0])],
                           [p for p in tib if p[1]>.415 and test(p[0])])
    trochlea=closest([p for p in femur if p[1]<.52 and p[2]>.015],pat)
    assert min(v["minimumSampledMm"] for v in knee.values())>3 and trochlea["minimumSampledMm"]>2
    attachments=[]
    for y in (.10,.16,.23,.30,.35,.381):
        v=[p for p in mem if abs(p[1]-y)<.015 and p[1]>.075 and p[1]<.410]
        first=closest([p for p in tib if abs(p[1]-y)<.025 and p[0]>.001],v)
        last=closest([p for p in fib if abs(p[1]-y)<.025 and p[0]<.046],v)
        attachments.append(dict(stationM=y,tibialMargin=first,fibularMargin=last))
    distal_triangles=[t for t in A["mesh_surface"](path) if min(p[1] for p in t)>.452 and max(p[1] for p in t)<.525]
    notch=[]
    for z in (-.018,-.014,-.010):
        heights=[distal_femoral_surface(distal_triangles,x,z) for x in (-.014,0.,.014)]
        if all(h is not None for h in heights):
            notch.append({"posteriorStationMm":z*1000,"femoralDistalHeightsMm":[h*1000 for h in heights],
                          "centralRecessionAboveLateralAndMedialMeanMm":(heights[1]-(heights[0]+heights[2])/2)*1000})
    chart_points=read(F/"semantic-readback.json")["chartPointsM"]
    landmarks={}
    for name,key in {"femoral-head":"femur","femoral-neck":"femur","greater-trochanter":"femur",
      "lesser-trochanter":"femur","linea-aspera":"femur","femoral-condyles":"femur","intercondylar-notch":"femur",
      "patella":"patella","tibial-plateau":"tibia","tibial-tuberosity":"tibia","tibial-anterior-crest":"tibia",
      "medial-malleolus":"tibia","fibular-head":"fibula","fibular-shaft":"fibula","lateral-malleolus":"fibula"}.items():
        point=chart_points[name]
        witness=min(groups[key]["points"],key=lambda p:dist(p,point))
        landmarks[name]={"bone":key,"chartPointM":point,"nearestNativeSurfaceM":witness,"distanceMm":dist(point,witness)*1000}
    return {"condyleToPlateau":knee,"patellaToTrochlea":trochlea,"membraneNearFacingBoneBorders":attachments,
            "attachmentInterpretation":"Same-chart margins approximate facing interosseous crests. Measured finite gaps remain; no welded enthesis or joint cartilage is asserted.",
            "landmarks":landmarks,"posteriorIntercondylarNotchRelief":notch,"kneeDetail":a.PIN(KNEE),
            "schemaAxes":{"x":"lateral positive","y":"proximal positive","z":"anterior positive","units":"metres"},
            "femoralHeadToKneeCoronalInclinationDegrees":degrees(atan2(.030,.914-.482)),
            "corticalArticularCartilage":"Facing surfaces are separated and cartilage, menisci and contact forces are outside this chart."}

def d14_components(field,seeds):
    dims,step,sign,coords,index=OLD["decode_field"](field)
    allowed=set(q for q in product(*(range(d) for d in dims)) if sign(q)>0)
    offsets=(*[(x,y,z) for x,y,z in product((-1,1),repeat=3)],
             (1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
    rows=[]
    sets=[]
    for name,pos in seeds.items():
        center=index(pos)
        assert center in allowed,(name,pos,center,sign(center))
        todo=[center];seen={center};outside=False
        for u in todo:
            if any(k==0 or k==d-1 for k,d in zip(u,dims)):outside=True
            for offset in offsets:
                v=tuple(x+y for x,y in zip(u,offset))
                if v in allowed and v not in seen:seen.add(v);todo.append(v)
        sets.append(seen)
        rows.append(dict(role=name,seedIndex=center,seedM=coords(center),positiveNodes=len(seen),reachesFieldExterior=outside))
    return {"effectiveGridDimensions":dims,"components":rows,"seedComponentsOverlap":bool(len(sets)>1 and (sets[0]&sets[1]))}

def medullary_fields():
    samples=[("femoral-local",[(5.,570,0),(9.,630,0),(12.,671,-1),(15.,713,-3),(19.,760,-3),(22.,810,-2)],
              (.012,.671,-.001),[(23.7,671,-1),(.2,671,-1),(12,671,8.5),(12,671,-11)]),
             ("tibial-local",[(-1,125,-1),(-2,164,0),(-3,200,2),(-3,240,3.5),(-3,279,4.7),(-3,318,5.4),(-3,351,5)],
              (-.003,.240,.0035),[(8.5,240,3.5),(-14.2,240,3.5),(-3,240,12.6),(-3,240,-5.4)])]
    actual=[]
    for site,path,seed,walls in samples:
        source=R/site/"export"/(site+".10d")
        field=source.with_suffix(".sdfb")
        for i in range(500):
            if source.is_file() and field.is_file():break
            time.sleep(2)
        else:raise RuntimeError(f"Pending native local field: {site}")
        raw=A["field_lattice"](field)
        positive=A["signed_series"](raw,path,step=.25)
        assert positive["positivePath"],(site,positive)
        negative=[]
        for point in walls:
            d=A["sample_tetra"](raw,point)
            if d is not None and d<0:
                negative.append({"pointMm":point,"nativeSignedMm":d*1000})
        assert len(negative)>=3,(site,negative)
        y=seed[1]
        exact=[0,1,0,-y]
        local=ray_contour(source,exact)["cavities"]
        full=ray_contour(PRIMARY,exact)["cavities"]
        assert len(local)==1
        local=local[0]
        exact_contour=min(full,key=lambda c:dist(c["centroidM"],local["centroidM"]))
        assert dist(exact_contour["centroidM"],local["centroidM"])<.0002
        assert abs(exact_contour["areaMm2"]-local["areaMm2"])<1
        actual.append({"role":site,"source":a.PIN(source),"nativeField":a.PIN(field),"route":positive,
                       "pathMm":path,"negativeCorticalSamples":negative,"matchingSourceContour":local,
                       "wholePrimaryContour":exact_contour,"nativeEffectiveGrid":d14_components(field,{site:seed})})
    return actual

def qa():
    primary=A["identity_from_10d"](PRIMARY)
    assert all(primary["has_"+k] for k in ("holo","sdfb","cbld","skl2"))
    assert primary["mesh_triangle_count"]>=5500 and prop(PRIMARY,24)==FIELD.read_bytes()
    assert struct.unpack_from("<3I",FIELD.read_bytes(),40)==(7,7,7)
    assert A["mesh_sections"](PRIMARY)==A["mesh_sections"](CONTROL)
    rig=rig_proof(PRIMARY)
    groups=components(PRIMARY)
    box=a.ROOT/"primary-crossing-proof";box.mkdir(exist_ok=True)
    copy=box/a.LEAF
    if not copy.exists():copy.write_bytes(PRIMARY.read_bytes())
    A["surface_pair_screen"](copy)
    crossing=box/"triangle-crossings.json"
    rep=read(crossing)
    assert not rep["nonAdjacentCrossings"],len(rep["nonAdjacentCrossings"])
    sections={}
    exact_controls={}
    for name,plane in a.EXACT.items():
        p=CUT/"diagnostics"/(name+".json")
        d=read(p)
        assert d["source_sha256"]==a.PIN(CONTROL)["sha256"] and d["cut_wall_triangles"]>=200
        assert {r["iri"] for r in d["pick_groups"] if r["surface_region"]==2}<={a.NEUTRAL}
        exact_controls[name]={"descriptor":a.PIN(p),"source":a.PIN(CONTROL),"plane":plane,
                              "tissueTriangles":d["cut_wall_triangles"],"unassignedPositiveTriangles":d["lumen_triangles"]}
    for n,(key,plane) in a.PICKS.items():
        source,field,target=(PRIMARY,FIELD,a.MED) if key=="medullary" else (MEM,MEMFIELD,a.CRURAL)
        p=CUT/"sections"/(n+".json")
        d=read(p)
        assert d["source_sha256"]==a.PIN(source)["sha256"],(n,d)
        assert d["lumen_triangles"]>=350 and d["cut_wall_triangles"]>=200,(n,d["lumen_triangles"],d["cut_wall_triangles"])
        assert {r["iri"] for r in d["pick_groups"] if r["surface_region"]==2}=={target}
        contour=ray_contour(source,plane)
        assert not contour["openVertices"]
        if key=="medullary":
            # A coronal plane can re-enter the longitudinally curved femoral bore.
            assert {c["centroidM"][1]>.47 for c in contour["cavities"]}=={False,True}
        else:
            assert len(contour["cavities"])==1,(n,contour["cavities"])
        if key=="crural":
            whole=ray_contour(PRIMARY,plane)["cavities"]
            own=contour["cavities"][0]
            match=min(whole,key=lambda x:dist(own["centroidM"],x["centroidM"]))
            assert dist(match["centroidM"],own["centroidM"])<.00012
            assert abs(match["areaMm2"]-own["areaMm2"])<1
        cap=CAP["section_caps"](field,plane)
        assert sum(z["triangles"] for z in cap)==d["lumen_triangles"],(n,cap,d["lumen_triangles"])
        if key=="medullary":
            assert {c["centroidM"][1]>.47 for c in cap}=={False,True}
            assert len(cap)<=len(contour["cavities"]),(n,cap)
            for c in cap:
                assert min(dist(c["centroidM"],r["centroidM"]) for r in contour["cavities"])<.06,(n,c)
        else:
            assert len(cap)==1,(n,cap)
        sections[n]={"descriptor":a.PIN(p),"source":a.PIN(source),"field":a.PIN(field),"plane":plane,
                     "targetIri":target,"wallTriangles":d["cut_wall_triangles"],"lumenTriangles":d["lumen_triangles"],
                     "closedNativeMeshSections":contour["cavities"],"positiveFieldCaps":cap,
                     "multiplicityInterpretation":"Curved femoral bore can enter the plane twice; three-dimensional independence is tested separately." if key=="medullary" else "One bounded in-plane through-aperture."}
    comps=d14_components(FIELD,{"femoral":(.012,.671,-.002),"tibial":(-.003,.25,.004)})
    local_fields=medullary_fields()
    lattice=A["field_lattice"](MEMFIELD)
    crural=A["signed_series"](lattice,[(27.1,381,-6),(27.1,381,6)],step=.15)
    assert crural["positivePath"],crural
    witnesses=[]
    for x,y,z in ((20.5,381,-.4),(33.6,381,-.4),(27.1,392,-.4),(27.1,369,-.4)):
        v=A["sample_tetra"](lattice,[x,y,z])
        assert v is not None and v<0,(x,y,z,v)
        witnesses.append({"xyzMm":[x,y,z],"signedDistanceMm":v*1000})
    stats=physical(groups)
    historical={k:a.PIN(Path("C:/github/anatomy")/v["path"],v["sha256"]) for k,v in ANCESTOR_FILES.items()}
    a.W(F/"native-geometry-readback.json",a.RIGHTS(primary=primary,field=a.PIN(FIELD),wholeLevelZeroMarrowConnectivity=comps,localizedSignedMarrowFields=local_fields,
            cruralThroughAperture=crural,cruralWallWitnesses=witnesses,rig=rig,exactSections=exact_controls,selectedSections=sections,
            compartmentOccupancy=s.OSTEOLOGICAL_OCCUPANCY,boneStrata=s.STRATA,
            rigLinkedBoneTeachingParameters={"values":s.BONE_PARAMETERS,"claimBasis":"ModelAssumption","basis":s.BONE_PARAMETER_BASIS,
                "nodes":[named(k) for k in ("femur","tibia","fibula","patella")]},
            meshComponentMeasurements={k:{name:value for name,value in g.items() if name!="points"} for k,g in groups.items()},
            properTriangleCrossingScreen=a.PIN(crossing),alignment=stats,predecessorFibulaPackage=historical,
            goldTemplate=a.PIN(a.GOLD),offsetMeasuredLandmarks={"lateralPlateauToApertureMm":57,"fibularHeadToApertureMm":31,
            "anatomicalReference":s.MORPH,"openingDimensionsMm":[10.4,19.0],"dimensionsComparison":s.MORPH2,
            "sourceUse":"Independent cadaver averages guide placement of the synthetic membrane passage; vascular patency is outside scope."}))

def view(source,target,label):
    if not target.exists():
        a.N(F,["preview","--asset",source,"--out",target],F/(label+"-preview.log"),timeout=400,gpu=True)
    r=read(target/"review-receipt.json")
    assert r["source"]["sha256"]==a.PIN(source)["sha256"]
    return {v["file"]:a.PIN(target/v["file"],v["sha256"]) for v in r["views"]}

def pack():
    semantic=read(F/"semantic-readback.json")
    assert semantic["osteologicalOccupancy"]==s.OSTEOLOGICAL_OCCUPANCY
    assert all(len(r["rigLinkedBoneReadback"])==4 for r in semantic["vaults"])
    manifest={"schema":"yaml-ld-q42/v2","assetId":a.IRI,"asset_id":a.IRI,
              "compartmentOccupancy":s.OSTEOLOGICAL_OCCUPANCY,"rigLinkedBoneTeachingParameters":s.BONE_PARAMETERS,
              "sectionScope":"Static left adult reference. Source-registered morphology and signed apertures.",
              "strata":{"L0":"Signed native cortical and membranous tissue","L1":"Static SKL2 lower-limb chart",
                        "L2":"Mechanical response outside scope","L3":"Outside scope","L4":"Cortical scale and articular regions",
                        "L5":"Outside scope","L6":"L6QuantumPhysics"},
              "license":"CC BY-NC-ND 4.0"}
    a.TX(F/"manifest.q42.yaml",s.HEAD+json.dumps(manifest,indent=2)+"\n")
    items=[]
    def keep(path,member,kind):
        assert path.is_file(),path
        items.append((f"read-{len(items)}",kind,member,path))
    keep(PRIMARY,a.LEAF,"10d");keep(FIELD,a.FIELD,"sdfb")
    if KEEP_TYPED_RIG:
        keep(KEEP_TYPED_RIG[0],"authoring/typed-native-rig.vibe","vibe")
        keep(KEEP_TYPED_RIG[1],"authoring/typed_rig_update.py","text")
    keep(CONTROL,"registered-sources/tissue-control.10d","10d")
    keep(MEM,"registered-sources/crural-membrane.10d","10d")
    keep(MEMFIELD,"registered-sources/crural-membrane.sdfb","sdfb")
    keep(KNEE,"registered-sources/registered-knee-detail.10d","10d")
    for site in ("femoral-local","tibial-local"):
        for kind in ("10d","sdfb"):
            name=site+"."+kind
            keep(R/site/"export"/name,"registered-sources/"+name,kind)
    for name in ("element.n3","element.q42",a.SLUG+".q42","element.shex","element.shacl.ttl","partonomy-rules.n3",
                 "authorship.n3","species.md","manifest.q42.yaml","semantic-readback.json","native-geometry-readback.json"):
        suffix=Path(name).suffix
        member=name if suffix==".q42" else "semantics/"+name
        keep(F/name,member,{".shex":"text",".md":"text"}.get(suffix,suffix[1:]))
    for folder in ("sections","diagnostics"):
        for p in (CUT/folder).glob("*.json"):keep(p,folder+"/"+p.name,"json")
    for stage in ("medullary","diagnostic","crural","sections","knee-detail","femoral-local","tibial-local"):
        keep(R/stage/"source.vibe","authoring/"+stage+".vibe","vibe")
    for name in ("author.py","semantics.py","finish.py"):
        keep(a.ROOT/name,"authoring/"+name,"text")
    code=s.HEAD.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(
       f'{{key:"{member}",kind:"{kind}",input:"{key}"}}' for key,kind,member,path in items)+"]};\n"
    a.TX(F/"source.vibe",code)
    args=["produce","--profile","files","--quality-profile","production16","--source",F/"source.vibe",
          "--out",F/a.HMC,"--export-dir",F/"export","--present",F/(a.SLUG+".html")]
    for key,kind,member,path in items:args.extend(["--input",key,kind,path])
    a.N(F,args,F/"native-package.log",timeout=400)
    for key,kind,member,path in items:assert a.PIN(F/"export"/member)["sha256"]==a.PIN(path)["sha256"]

def validate():
    ledger=[{"name":"height_or_length_m","value":.907,"claim_basis":"Derived"},
            {"name":"body_mass_kg","value":None,"claim_basis":"Unknown"},
            {"name":"cortical_bmd_g_cm3","value":1.15,"claim_basis":"ModelAssumption"},
            {"name":"cortical_bmd_mg_cm3","value":1150,"claim_basis":"ModelAssumption"},
            {"name":"trabecular_bv_tv","value":0.18,"claim_basis":"ModelAssumption"},
            {"name":"kinematic_solver_regime","value":"Static alignment","claim_basis":"ModelAssumption"},
            {"name":"joint_swing_twist_limits","value":[0,0,0,0],"claim_basis":"ModelAssumption"},
            {"name":"musculotendon_actuation_pathways","value":None,"claim_basis":"Unknown"},
            {"name":"multiscale_strata_l0_l6","value":["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"claim_basis":"Derived"}]
    a.W(F/"model-parameter-ledger.json",a.RIGHTS(fields=ledger))
    arguments={"subject_class":"HumanAnatomy","asset_10d_path":str(F/"export"/a.LEAF),"fields":ledger,
          "data_ttl":(F/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(F/"element.shacl.ttl").read_text(encoding="utf-8")}
    messages=[{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":"wave73","version":"1"}}},
              {"jsonrpc":"2.0","method":"notifications/initialized"},
              {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":arguments}}]
    env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=a.ROOT.as_posix())
    p=subprocess.run([str(SYN),"mcp"],cwd=F,input="\n".join(map(json.dumps,messages))+"\n",encoding="utf-8",capture_output=True,env=env,check=True,timeout=160)
    output=next(r for r in map(json.loads,p.stdout.splitlines()) if r.get("id")==2)
    report=output["result"]["structuredContent"]
    assert report["status"]=="pass" and report["shacl_extension_validation"]["conforms"],report
    a.W(F/"native-model-validation.json",a.RIGHTS(response=output))

def strict_output():
    def reopen():
        root=F/"strict";root.mkdir(exist_ok=True)
        a.N(F,["produce","--reopen",F/a.HMC,"--out",root/a.HMC,"--export-dir",root/"export"],F/"native-strict.log",timeout=350)
        assert a.PIN(root/a.HMC)["sha256"]==a.PIN(F/a.HMC)["sha256"]
    def outputs():
        p=F/"native-output-verification.log"
        a.N(F,["verify-outputs",F/"export"],p,timeout=280)
        assert read(p)["overall_technical_status"]=="pass"
    with ThreadPoolExecutor(3) as t:list(t.map(lambda f:f(),(reopen,outputs,validate)))

def handoff():
    geo=read(F/"native-geometry-readback.json")
    preview=F/"preview"
    images={k:a.PIN(preview/f"{n}-view-assumed.png") for k,n in
            (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    extra_previews=list(view(KNEE,a.ROOT/"knee-detail-preview","knee-detail").values())
    strict=a.PIN(F/"strict"/a.HMC)
    files={"leaf":a.PIN(F/"export"/a.LEAF),"field":a.PIN(F/"export"/a.FIELD),"bundle":a.PIN(F/a.HMC),
           "structureVault":a.PIN(F/(a.SLUG+".q42")),"elementVault":a.PIN(F/"element.q42")}
    scope="Complete representative female left femur, patella, tibia and fibula on one metric alignment chart. Two separate contained medullary corridors and a through-going proximal interosseous membrane aperture. Exact knee and crural planes plus registered cavity companions."
    opened="The chart is synthetic. Cartilage, menisci, dynamic alignment, tissue mechanics, vascular patency, patient calibration, visitor acceptance and qualified clinical review remain open. The whole 56 sampling can alias thin cortex near oblique ends; separate geometric containment, clean planar picks and same-chart local signed controls establish the nominated marrow scope."
    receipts=[a.PIN(F/n) for n in ("native-geometry-readback.json","semantic-readback.json","native-model-validation.json",
          "native-output-verification.log","native-strict.log","model-parameter-ledger.json")]
    row=dict(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,scope=scope,openScope=opened,mode="repaired",
             packageRoot=a.ROOT.as_posix(),files=files,threeViews=images,strictHmc=strict,reviewEvidence=receipts)
    selection=a.ROOT/"selection.json";a.W(selection,a.RIGHTS(rows=[row]))
    all_items=[*files.values(),strict,*images.values(),*extra_previews,*receipts,a.PIN(selection),
               a.PIN(preview/"review-receipt.json"),a.PIN(a.ROOT/"knee-detail-preview/review-receipt.json"),a.PIN(F/"source.vibe")]
    for folder in ("semantics","sections","diagnostics","registered-sources","authoring"):
        all_items.extend(a.PIN(p) for p in (F/"export"/folder).rglob("*") if p.is_file())
    out=a.ROOT/"producer-handoff.json"
    a.W(out,a.RIGHTS(assetId=a.IRI,job=a.JOB,producer=a.PRODUCER,memberKey="outputs/"+a.LEAF,sourceMemberKey="outputs/"+a.LEAF,
        indexedFiles=files,hmc=files["bundle"],strictHmc=strict,reopenMatch=True,reviewedScope=[scope],openScope=[opened],compartmentOccupancy=s.OSTEOLOGICAL_OCCUPANCY,
        nativeTypedBoneParameters=geo.get("rerigProof",{}).get("typedNativeScalars"),
        rigLinkedBoneTeachingParameters=geo.get("rigLinkedBoneTeachingParameters",dict(values=s.BONE_PARAMETERS,claimBasis="ModelAssumption",basis=s.BONE_PARAMETER_BASIS,nodes=[named(k) for k in ("femur","tibia","fibula","patella")])),
        primary10D=geo["primary"],cavityIriGate=dict(passConfirmed=True,sections=geo["selectedSections"],rig=geo["rig"]),
        exactPlanes=geo["exactSections"],morphologyCompanions={
          "coronal-femoro-tibio-fibular-column":dict(rule="9a",companion="coronal-femoro-tibio-fibular-column-offset-medullary",
               normal=[0,0,1],offsetDeltaMm=4.5,reason="Offset eliminates the intersecting membrane aperture from the aggregate marrow cut."),
          "axial-crural-tibia-fibula":dict(rule="9d",companion="axial-crural-tibia-fibula-offset-coronal-membrane-window",
               normal=[0,0,1],normalAngleDegrees=90,reason="Transverse to the membrane aperture’s anteroposterior axis; whole crural interval remains open.")},
        artifacts=list({p["path"]:p for p in all_items}.values())))
    print(a.PIN(out),a.PIN(selection),flush=True)

if __name__=="__main__":
    for val in sys.argv[1:]:
        if val=="qa":qa()
        if val=="preview":view(PRIMARY,F/"preview","primary")
        if val=="pack":pack()
        if val=="verify":strict_output()
        if val=="handoff":handoff()
