"""Check consistency of conformer outputs across runs."""

import json

from audit.v2 import review_outputs as base
from audit.v2.review_service import encode

GEOMETRY = {f"L2Q{i}" for i in range(19, 28)} | {"L2Q36", "L2Q46", "L4Q9", "L4Q68", "L5Q8", "L5Q46"}
EXPORTS = {"L2Q28", "L2Q29", "L2Q30", "L4Q63"}
# This is embedded inside the same deny-by-default worker as the normal replay.
DESCRIBE = r"""
def describe(obj):
    mols=[]
    def walk(x,path,depth):
        if depth>10 or len(mols)>=64:return
        if isinstance(x,Chem.Mol):
            cs=x.GetConformers()
            m=dict(path=path[:100],count=x.GetNumConformers(),three=sum(int(c.Is3D()) for c in cs))
            if x.HasProp('SelectedOriginalConformerIds'):
                raw=x.GetProp('SelectedOriginalConformerIds')
                if len(raw)<180 and all(t.isdecimal() for t in raw.split(',')):
                    ids=[int(t) for t in raw.split(',')]
                    if len(ids)==m['count']:m['original']=ids
            mols.append(m)
        elif isinstance(x,dict):
            for k,v in x.items():walk(v,path+'['+str(k)[:30]+']',depth+1)
        elif isinstance(x,(list,tuple,set)):
            for j,v in enumerate(x):walk(v,path+'['+str(j)+']',depth+1)
    walk(obj,'',0)
    if isinstance(obj,Chem.Mol):kind='Mol'
    elif isinstance(obj,str):kind='str'
    else:kind=type(obj).__name__[:32]
    return dict(kind=kind,mols=mols)
"""
WORKER = (
    base.WORKER.replace("def tidy(", DESCRIBE + "\ndef tidy(")
    .replace(
        "value=tidy(run(func,args,data['task'],i))",
        "original=run(func,args,data['task'],i)\n                value=tidy(original)",
    )
    .replace(
        "else:out.append(dict(value=value))", "else:out.append(dict(value=value,meta=describe(original)))"
    )
)


def select(e, rec):
    if e["length"] or e["turn"] == "chemistry" or e["task"] in EXPORTS:
        return False
    return any(
        x.get("value") is not None and (e["task"] in GEOMETRY or "[H]" in json.dumps(x["value"]))
        for x in rec.get("rows", [])
    )


def reconcile(old, now):
    if old.get("value") is None:
        return None
    if "meta" not in now or encode(old["value"]) != encode(now.get("value")):
        return {"unverified": True}
    return now["meta"]
