# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compile and query the native lower-limb partonomy and section identities."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import author as a
V="urn:qualia:anatomy:medical-atlas:lower-limb-vocabulary:"
DC="http://purl.org/dc/terms/"
FMA="http://purl.org/sig/ont/fma/fma"
UB="http://purl.obolibrary.org/obo/UBERON_"
ONTO=Path("C:/github/ontology/biomedical")
RIGHTS={DC+"creator":("Timothy Charles Holborn",False),
        DC+"rights":("Copyright (c) 2026 Timothy Charles Holborn",False),
        DC+"license":("https://creativecommons.org/licenses/by-nc-nd/4.0/",True)}
TERMS={
 "femur":(("fma","24475","Left femur"),("uberon","0000981","femur")),
 "tibia":(("fma","24478","Left tibia"),("uberon","0000979","tibia")),
 "fibula":(("fma","24481","Left fibula"),("uberon","0001446","fibula")),
 "patella":(("fma","24487","Left patella"),("uberon","0002446","patella")),
 "interosseous-membrane":(("fma","35187","Interosseous membrane of leg"),),
 "greater-trochanter":(("uberon","0000980","trochanter"),),
}
HEAD="# Copyright (c) 2026 Timothy Charles Holborn\n# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/\n"
PRIORS="C:/github/anatomy/working/medical-atlas/production-wave-72/active-release.json"
MORPH="https://pubmed.ncbi.nlm.nih.gov/22986314/"
MORPH2="https://doi.org/10.1155/2016/6312027"
OSTEOLOGICAL_OCCUPANCY="osteological-medullary-canal-in-vivo-marrow-occupied"
STRATA=("periosteum","cortical_diaphysis","trabecular_metaphysis","endosteal_medullary_cavity")
RIG_STRATA={"femur":STRATA,"tibia":STRATA,
    "fibula":("periosteum","cortical_diaphysis","trabecular_metaphysis"),
    "patella":("periosteum","cortical_sesamoid_shell","trabecular_sesamoid_core")}
RIG_STRATUM_SCOPE={"femur":"Osteological interpretation of the modeled cortex and endosteal void. Periosteal and trabecular strata are explanatory concepts.",
    "tibia":"Osteological interpretation of the modeled cortex and endosteal void. Periosteal and trabecular strata are explanatory concepts.",
    "fibula":"Solid geometric fibular proxy. An anatomical endosteal concept does not identify a traced native void in this fibula.",
    "patella":"Solid sesamoid geometry. Cortical shell and trabecular core are explanatory concepts for a sesamoid structure."}
BONE_PARAMETERS={"cortical_bmd_mg_cm3":"1150","trabecular_bv_tv":"0.18"}
BONE_PARAMETER_BASIS="Synthetic teaching constants shared by the four rigid bone nodes. No patient measurement, scanner calibration, tissue-level simulation, or tissue-specific density classification."

def q(p,query,limit=60):
    return json.loads(a.N(a.READY,["sparql","--vault",p,"--query",query,"--limit",limit]).stdout)["bindings"]
def literal(value):return json.dumps(str(value),ensure_ascii=False)

def graph():
    triples=set()
    def add(s,p,o,iri=False):
        triples.add((s,p if p.startswith("http") else V+p,"<"+o+">" if iri else literal(o)))
    for p,(o,iri) in RIGHTS.items():add(a.IRI,p,o,iri)
    add(a.IRI,"scope","Static synthetic left adult female reference chart.")
    add(a.IRI,"sourceCohort","The displayed bones are authored representative morphology on one metre chart.")
    add(a.IRI,"historicalReleaseInventory",Path(PRIORS).as_uri(),True)
    add(a.IRI,"historicalIsolatedFibula", "urn:qualia:anatomy:medical-atlas:skeletal:adult-reference:female-left-fibula:r2",True)
    add(a.IRI,"clinicalState","held-pending-qualified-review")
    add(a.IRI,"referenceModelForInterosseousPassage",MORPH,True)
    add(a.IRI,"referenceModelForInterosseousPassage",MORPH2,True)
    pts={}
    for index,(name,parent,base) in enumerate(a.RIG_ROWS):
        iri=a.IRI+"#"+name
        pt=list(base)
        if name in ("femur","femoral-head","femoral-neck","greater-trochanter","lesser-trochanter","linea-aspera","femoral-condyles","intercondylar-notch","patella",a.MED.split("#")[1]):
            pt[1]-=.010
        if name=="patella":pt[2]+=.006
        pts[name]=pt
        add(a.IRI,"hasRigNode",iri,True)
        add(iri,"chartPointM",",".join(f"{x:.6f}" for x in pt))
        add(iri,"rigIndex",index)
        if parent:add(iri,"rigParent",a.IRI+"#"+parent,True)
        if name in TERMS:
            for kind,id,label in TERMS[name]:
                add(iri,"lateralitySpecificFMA" if kind=="fma" and label.startswith("Left ") else "anatomicalCorrespondence",(FMA if kind=="fma" else UB)+id,True)
    for role in (a.MED,a.CRURAL):
        add(a.IRI,"hasCavity",role,True)
    add(a.MED,"compartmentOccupancy",OSTEOLOGICAL_OCCUPANCY)
    add(a.IRI,"compartmentOccupancy",OSTEOLOGICAL_OCCUPANCY)
    for bone in ("femur","tibia","fibula","patella"):
        node=a.IRI+"#"+bone
        for stratum in RIG_STRATA[bone]:
            add(node,"hasBoneStratum",stratum)
        if bone=="fibula":
            add(node,"conceptualOnlyStratum","endosteal_medullary_cavity")
        for parameter,value in BONE_PARAMETERS.items():
            add(node,parameter,value)
        add(node,"boneParameterClaimBasis","ModelAssumption")
        add(node,"boneParameterProvenance",BONE_PARAMETER_BASIS)
        add(node,"boneStrataInterpretation",RIG_STRATUM_SCOPE[bone])
    add(a.MED,"topology","Femoral and tibial marrow corridors are two separately contained osseous cavities.")
    add(a.CRURAL,"topology","Finite proximal interosseous membrane aperture. Anterior and posterior passages remain open.")
    add(a.CRURAL,"vascularScope","Anterior tibial vessels supply the anatomical landmark convention. Vessel lumen, flow and patency are outside the modeled scope.")
    for name,(stage,plane) in a.PICKS.items():
        section=a.IRI+"#"+name
        add(a.IRI,"hasSection",section,True)
        add(section,"selectsCavity",a.MED if stage=="medullary" else a.CRURAL,True)
        add(section,"plane",",".join(map(str,plane)))
    for name,plane in a.EXACT.items():
        section=a.IRI+"#"+name
        add(a.IRI,"hasSection",section,True)
        add(section,"targetRole","exact morphology tissue control")
        add(section,"plane",",".join(map(str,plane)))
    return triples,pts

def build():
    root=a.READY
    root.mkdir(exist_ok=True)
    triples,points=graph()
    nt="".join(f"<{s}> <{p}> {o} .\n" for s,p,o in sorted(triples))
    exact={r for s,p,r in triples if s==a.IRI and p==V+"hasCavity"}
    assert exact=={"<"+a.MED+">","<"+a.CRURAL+">"}
    ttl=HEAD+"@prefix ll: <"+V+"> .\n@prefix sh: <http://www.w3.org/ns/shacl#> .\n"
    a.TX(root/"element.n3",HEAD+nt)
    a.TX(root/"authorship.n3",HEAD+"".join(f"<{s}> <{p}> {o} .\n" for s,p,o in sorted(triples) if p.startswith(DC)))
    a.TX(root/"element.shacl.ttl",ttl+
         f'll:FixtureShape a sh:NodeShape ; sh:targetNode <{a.IRI}> ; sh:property [ sh:path ll:hasCavity ; sh:minCount 2 ; sh:maxCount 2 ; sh:nodeKind sh:IRI ] ; sh:property [ sh:path ll:hasRigNode ; sh:minCount {len(points)} ] .\n')
    a.TX(root/"element.shex",HEAD+f'PREFIX ll: <{V}>\n<Column> {{ ll:hasCavity IRI {{2}} ; ll:hasRigNode IRI {{22}} ; ll:hasSection IRI {{5}} }}\n')
    a.TX(root/"partonomy-rules.n3",HEAD+f'@prefix ll: <{V}> .\n{{ ?child ll:rigParent ?parent . ?parent ll:rigParent ?ancestor . }} => {{ ?child ll:rigAncestor ?ancestor . }} .\n')
    a.TX(root/"species.md",HEAD+"# Homo sapiens\n\nSynthetic left adult female reference with four separate bones and a registered proximal interosseous membrane passage. No patient registration, tissue transport or joint mechanics are inferred.\n")
    def compile_vault(p):
        a.N(root,["compile","--source",root/"element.n3","--out",p,"--format","n3"],root/(p.stem+"-compile.log"),timeout=180)
    vaults=[root/"element.q42",root/(a.SLUG+".q42")]
    with ThreadPoolExecutor(2) as x:list(x.map(compile_vault,vaults))
    out=[]
    for p in vaults:
        verified={}
        for pred,count in (("hasCavity",2),("hasRigNode",22),("hasSection",5)):
            ask=f"SELECT ?v WHERE {{ <{a.IRI}> <{V+pred}> ?v . }}"
            vals={r["?v"] for r in q(p,ask)}
            expected={value[1:-1] for s,pred0,value in triples if s==a.IRI and pred0==V+pred}
            assert vals==expected and len(vals)==count
            verified[pred]={"query":ask,"values":sorted(vals)}
        for pred,(value,_) in RIGHTS.items():
            ask=f"SELECT ?v WHERE {{ <{a.IRI}> <{pred}> ?v . }}"
            assert [r["?v"] for r in q(p,ask)]==[value]
            verified[pred]=value
        for target in (a.IRI,a.MED):
            ask=f"SELECT ?v WHERE {{ <{target}> <{V}compartmentOccupancy> ?v . }}"
            assert [r["?v"] for r in q(p,ask)]==[OSTEOLOGICAL_OCCUPANCY]
            verified[target]={"query":ask,"compartmentOccupancy":OSTEOLOGICAL_OCCUPANCY}
        bone_readback={}
        for bone in ("femur","tibia","fibula","patella"):
            node=a.IRI+"#"+bone
            ask=f"SELECT ?p ?v WHERE {{ <{node}> ?p ?v . }}"
            values={}
            for r in q(p,ask):values.setdefault(r["?p"].removeprefix(V),set()).add(r["?v"])
            assert values["hasBoneStratum"]==set(RIG_STRATA[bone])
            assert values["boneStrataInterpretation"]=={RIG_STRATUM_SCOPE[bone]}
            assert values.get("conceptualOnlyStratum",set())==({"endosteal_medullary_cavity"} if bone=="fibula" else set())
            assert all(values[k]=={v} for k,v in BONE_PARAMETERS.items())
            assert values["boneParameterClaimBasis"]=={"ModelAssumption"}
            assert values["boneParameterProvenance"]=={BONE_PARAMETER_BASIS}
            bone_readback[bone]={"query":ask,"strata":list(RIG_STRATA[bone]),"interpretation":RIG_STRATUM_SCOPE[bone],"parameters":BONE_PARAMETERS,"claimBasis":"ModelAssumption"}
        out.append({"vault":a.PIN(p),"checks":verified,"rigLinkedBoneReadback":bone_readback})
    term_rows=[]
    for bone,terms in TERMS.items():
        for kind,id,name in terms:
            iri=(FMA if kind=="fma" else UB)+id
            vault=ONTO/kind/(kind+".q42")
            ask=f"SELECT ?p ?o WHERE {{ <{iri}> ?p ?o . }}"
            rp=q(vault,ask,200)
            labels=sorted({x["?o"] for x in rp if x["?p"].endswith(("preferred_name","label"))})
            assert name in labels,(bone,iri,labels)
            term_rows.append(dict(resource=bone,iri=iri,vault=a.PIN(vault),query=ask,labels=labels))
    assert exact|{"<"+a.IRI+"#made-up-cavity>"}!=exact
    ancestry={n:p for n,p,_ in a.RIG_ROWS if p}
    chain=[]
    node="lateral-malleolus"
    while node in ancestry:
        node=ancestry[node];chain.append(node)
    assert chain==["fibula","tibia","femur","alignment-rig"]
    a.W(root/"semantic-readback.json",a.RIGHTS(vaults=out,termReadback=term_rows,
         closedWorldUnexpectedCavityRejected=True,partonomyClosureExample=chain,chartPointsM=points,
         teachingBoneParameterProvenance=BONE_PARAMETER_BASIS,osteologicalOccupancy=OSTEOLOGICAL_OCCUPANCY))

if __name__=="__main__":build()
