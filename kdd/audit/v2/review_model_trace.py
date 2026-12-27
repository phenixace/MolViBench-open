"""Trace returned values for modeling tasks."""

import hashlib
from pathlib import Path

from audit.v2 import review_outputs as base
from audit.v2.review_service import encode

TRACE = r"""
events=[]
def observe(fn,attr,*a,**kw):
    value=fn(*a,**kw)
    try:
        owner=getattr(fn,'__self__',None)
        if attr in ('fit','predict','score','fit_predict','cross_val_score','accuracy_score','r2_score','mean_squared_error','root_mean_squared_error'):
            target=a[0] if a else kw.get('X')
            shape=list(np.shape(target))
            if attr=='cross_val_score':shape=list(np.shape(a[1]))
            y=None
            if attr in ('score','r2_score','mean_squared_error','root_mean_squared_error','accuracy_score'):y=float(value)
            if attr in ('predict','cross_val_score') and len(value)<=100:y=np.array(value,dtype=float).tolist()
            if len(events)<100:events.append([attr,type(owner).__name__,shape,y])
    except Exception:pass
    return value
space['_mvb_obs']=observe
class Observe(ast.NodeTransformer):
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'fit','predict','score','fit_predict','cross_val_score','accuracy_score','r2_score','mean_squared_error','root_mean_squared_error'}:return node
        return ast.copy_location(ast.Call(func=ast.Name(id='_mvb_obs',ctx=ast.Load()),args=[node.func,ast.Constant(name),*node.args],keywords=node.keywords),node)
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + TRACE + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func", "events.clear(); value=tidy(run(func")
    .replace("else:out.append(dict(value=value))", "else:out.append(dict(value=value,events=events.copy()))")
)
CACHE = Path(__file__).resolve().parents[2] / "runs/evaluation_v2/human/prior-execution" / "full-preview"


def path_for(i, rows):
    return CACHE / (i + "-" + hashlib.sha256(encode(rows)).hexdigest()[:16] + ".zlib")
