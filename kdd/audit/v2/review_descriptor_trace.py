"""Capture molecules at property calls in the usual isolated execution environment.
Keep only traces reproducing every original return. No original return is replaced.
"""


from audit.v2 import review_outputs as base

TASKS = {f"L4Q{q}" for q in (22, 26, 28, 29, 32, 35, 36, 37, 38, 44, 45, 47, 51, 54, 55, 57)}
TRACE = r"""
events=[]
def measured(fn,name,*values,**kwargs):
    result=fn(*values,**kwargs)
    try:
        if values and isinstance(values[0],Chem.Mol) and type(result) in (int,float,str):
            m=Chem.Mol(values[0])
            smi=Chem.MolToSmiles(m)
            if len(smi)<150 and len(str(result))<50 and len(events)<60:
                events.append([name,smi,result])
    except Exception:pass
    return result
space['_mvb_measure']=measured
class Observe(ast.NodeTransformer):
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'MolLogP','CalcMolFormula','GetFormalCharge','TPSA','CalcTPSA','MolMR','MolWt','ExactMolWt','CalcExactMolWt','qed'}:return node
        return ast.copy_location(ast.Call(func=ast.Name(id='_mvb_measure',ctx=ast.Load()),args=[node.func,ast.Constant(name),*node.args],keywords=node.keywords),node)
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + TRACE + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func", "events.clear(); value=tidy(run(func")
    .replace(
        "else:out.append(dict(value=value))", "else:out.append(dict(value=value,descriptor=events.copy()))"
    )
)
