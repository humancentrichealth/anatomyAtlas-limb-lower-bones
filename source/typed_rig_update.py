# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Rebind the typed teaching rig while requiring unchanged geometry and signed field bytes."""
from collections import defaultdict
from pathlib import Path
from struct import unpack_from
import json
import shutil
import time
import finish as f
import semantics as s

a=f.a
old=f.PRIMARY
replay=a.ROOT/"native-typed-rig-replay"
replacement=replay/"export"/a.LEAF
replacement_field=replay/"export"/a.FIELD
preceding_cut=f.CUT

def replay_cut():
    rows=['// Copyright (c) 2026 Timothy Charles Holborn',
          '// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/',
          'requires [capability("capability.invoke")];']
    name,(_,plane)=next((n,entry) for n,entry in a.PICKS.items() if entry[0]=="medullary")
    a.A["cut"](rows,"renewed","\"rigged-primary\"",plane)
    folder=a.A["run_native_source"](a.ROOT/"native-typed-section",
        a.A["file_bank"](rows,{f"sections/{name}.json":"renewed.descriptor"}),
        [("rigged-primary","10d",replacement)])
    for category in ("sections","diagnostics"):
        for old in (preceding_cut/category).glob("*.json"):
            p=folder/category/old.name
            p.parent.mkdir(exist_ok=True)
            if not p.exists():shutil.copyfile(old,p)
    return folder,name

def complete():
    for i in range(850):
        if replacement.is_file() and replacement_field.is_file() and (a.ROOT/"producer-handoff.json").is_file():break
        time.sleep(2)
    else:raise SystemExit("The typed rig replay has not yet emitted a native leaf and signed field.")
    assert f.prop(replacement,1)==f.prop(old,1)
    assert f.prop(replacement,24)==f.prop(old,24)==replacement_field.read_bytes()==f.FIELD.read_bytes()
    rig=f.rig_proof(replacement)
    b=f.prop(replacement,16)
    values={}
    for key in ("femur","tibia","fibula","patella"):
        node=f.named(key)
        p,=[i for i in range(32,len(b)-7) if b[i:i+8]==f.qhash(node)]
        bmd,fraction=unpack_from("<ff",b,p+32)
        assert abs(bmd-1150)<.001 and abs(fraction-.18)<1e-6,(key,bmd,fraction)
        values[key]={"rigNode":node,"cortical_bmd_mg_cm3":bmd,"trabecular_bv_tv":fraction}
    rebinding,name=replay_cut()
    archived=a.ROOT/"scratch-before-typed-native-metadata"
    archived.mkdir()
    for p in (a.ROOT/"producer-handoff.json",a.ROOT/"selection.json",f.F):
        p.rename(archived/p.name)
    prev=archived/"canonical"
    f.F.mkdir()
    for name0 in ("authorship.n3","element.n3","element.q42","element.shacl.ttl","element.shex","partonomy-rules.n3",
        "semantic-readback.json","species.md",a.SLUG+".q42"):
        shutil.copyfile(prev/name0,f.F/name0)
    report=f.read(prev/"native-geometry-readback.json")
    assert report["primary"]["sha256"]==a.PIN(old)["sha256"]
    new=f.read(rebinding/"sections"/(name+".json"))
    prior=f.read(preceding_cut/"sections"/(name+".json"))
    assert new["source_sha256"]==a.PIN(replacement)["sha256"]
    assert {k:v for k,v in prior.items() if k!="source_sha256"}=={k:v for k,v in new.items() if k!="source_sha256"}
    report["primary"]=a.A["identity_from_10d"](replacement)
    report["rig"]=rig
    src=report["selectedSections"][name]
    src["source"]=a.PIN(replacement)
    src["descriptor"]=a.PIN(rebinding/"sections"/(name+".json"))
    report["rerigProof"]={"identicalInlineMesh":True,"identicalInlineAndCompanionSdfb":True,
        "previousPrimary":a.PIN(old),"typedPrimary":a.PIN(replacement),
        "sameNativeCutExceptSourceSha":True,"typedNativeScalars":values,"claimBasis":"ModelAssumption",
        "source":a.PIN(replay/"source.vibe")}
    a.W(f.F/"native-geometry-readback.json",report)
    f.PRIMARY=replacement
    f.CUT=rebinding
    f.KEEP_TYPED_RIG=(replay/"source.vibe",a.ROOT/"typed_rig_update.py")
    f.view(f.PRIMARY,f.F/"preview","primary")
    f.pack()
    f.strict_output()
    f.handoff()

if __name__=="__main__":complete()
