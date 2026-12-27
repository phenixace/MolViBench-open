"""Trace API calls used by molecular property checks."""


from audit.v2 import review_outputs as base

# Kept separate from the frozen executable and from the anonymous submissions.
TRACE = r"""
events=[]
def observe(fn, name, *a, **kw):
    value=fn(*a,**kw)
    try:
        if len(events)>220:return value
        k=data['task']
        if k=='L5Q8' and name=='EmbedMultipleConfs':
            m=Chem.RemoveHs(a[0] if a else kw['mol'])
            events.append(['embed',Chem.MolToSmiles(m),int(kw.get('numConfs',a[1] if len(a)>1 else 10)),len(value)])
        elif k=='L4Q59' and name=='MolFromSmiles' and a and type(a[0])==str:
            events.append(['parse',a[0][:50],None if value is None else Chem.MolToSmiles(value)])
        elif k=='L4Q60' and name in ('info','warning','debug','error','print','_log','append') and a:
            msg=' '.join(map(str,a))[:220]
            if any(t in msg.lower() for t in ('skip','product','reaction','>>','yield','empty')):
                events.append([name,msg])
        elif k.startswith('L4') and name in ('MolLogP','qed','MolWt','ExactMolWt','CalcExactMolWt','TPSA','CalcTPSA','GetFormalCharge','MolToSmiles') and a and isinstance(a[0],Chem.Mol):
            s=Chem.MolToSmiles(Chem.Mol(a[0]))
            if len(s)<135 and type(value) in (float,int,str):
                events.append([name,s,value])
    except Exception:pass
    return value
space['_mvb_obs']=observe
class Observe(ast.NodeTransformer):
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'EmbedMultipleConfs','MolFromSmiles','info','warning','debug','error','print','_log','append','MolLogP','qed','MolWt','ExactMolWt','CalcExactMolWt','TPSA','CalcTPSA','GetFormalCharge','MolToSmiles'}:return node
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
