"""Collect extra evidence under the existing isolated worker. No candidate imports or labels."""


from audit import review_outputs as base

TRACE = r"""
events=[]
models=[]
def capture(fn,name,*a,**kw):
    result=fn(*a,**kw)
    try:
        if len(events)>600:return result
        owner=getattr(fn,'__self__',None)
        if name in ('fit','predict') and data['task'] in ('L5Q54','L5Q55','L5Q63'):
            if not type(owner).__module__.startswith('sklearn.'):
                return result
            if not any(owner is model for model in models):
                models.append(owner)
            mid=next(i for i,model in enumerate(models) if owner is model)
            x=np.array(a[0] if a else kw['X'])
            if len(x.shape)==2 and x.size<=300000:
                bits=bool(np.all((x==0)|(x==1)))
                y=a[1] if name=='fit' and len(a)>1 else kw.get('y') if name=='fit' else result
                events.append([name,type(owner).__name__,list(x.shape),[np.flatnonzero(row).tolist() for row in x] if bits else None,tidy(y),mid])
        elif name in ('ClusterData','fit_predict'):
            events.append([name,tidy(result)])
        elif name in ('MMFFOptimizeMolecule','MMFFOptimizeMoleculeConfs'):
            m=a[0] if a else kw['mol']
            opt=name=='MMFFOptimizeMolecule'
            step=kw.get('maxIters',a[2] if len(a)>2 else 200)
            variant=kw.get('mmffVariant',a[1] if opt and len(a)>1 else a[3] if not opt and len(a)>3 else 'MMFF94')
            codes=[result] if opt else [r[0] for r in result]
            events.append(['opt',Chem.MolToSmiles(Chem.RemoveHs(m)),step,variant,tidy(codes),bool(m.GetNumConformers() and m.GetConformer().Is3D())])
        elif name in ('qed','TPSA','CalcTPSA','MolWt','MolLogP','NumHDonors','NumHAcceptors','CalcNumHBD','CalcNumHBA') and a and isinstance(a[0],Chem.Mol):
            s=Chem.MolToSmiles(a[0])
            if override=='tie' and name in ('qed','TPSA','CalcTPSA'):
                return 0.5 if name=='qed' else replacements[s]
            if data['task']=='L5Q32' and override and (('qed' if name=='qed' else 'tpsa' if 'TPSA' in name else '')==override):
                return replacements[s]
            events.append([name,s,float(result)])
        elif name in ('BulkTanimotoSimilarity','TanimotoSimilarity') and data['task'] in ('L5Q59','L5Q61'):
            events.append(['sim',tidy(result)])
    except Exception:pass
    return result
def caught():
    exc=sys.exc_info()[1]
    if len(events)<35:events.append(['caught',type(exc).__name__,str(exc)[:145]])
space['_capture_mvb']=capture
space['_caught_mvb']=caught
class Observe(ast.NodeTransformer):
    def visit_ExceptHandler(self,node):
        self.generic_visit(node)
        node.body.insert(0,ast.parse('_caught_mvb()').body[0])
        return node
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'ClusterData','fit_predict','qed','CalcTPSA','TPSA','MolWt','NumHDonors','NumHAcceptors','MolLogP','CalcNumHBA','CalcNumHBD','BulkTanimotoSimilarity','TanimotoSimilarity','fit','predict','MMFFOptimizeMolecule','MMFFOptimizeMoleculeConfs'}:return node
        return ast.copy_location(ast.Call(func=ast.Name(id='_capture_mvb',ctx=ast.Load()),args=[node.func,ast.Constant(name),*node.args],keywords=node.keywords),node)
def probe(args,k,i):
    global override,replacements
    events.clear()
    models.clear()
    override=None
    result=tidy(run(func,args,k,i))
    observed=events.copy()
    extra={}
    if k=='L5Q32' and len(args[0])>5 and result:
        for prop in ['qed','tpsa']:
            series={s:v for op,s,v in observed if op==('qed' if prop=='qed' else 'TPSA') or (prop=='tpsa' and op=='CalcTPSA')}
            if len(series)!=len(args[0]):continue
            override=prop
            replacements=dict(zip(series,reversed(list(series.values()))))
            extra[prop]=tidy(run(func,args,k,i))
        if len(args[0])>=10 and all(isinstance(s,str) for s in args[0]):
            # Counterfactuals only. Keep the real output and descriptor trace separate.
            ordered=[Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in args[0]]
            override='tie'
            for parity in (0,1):
                replacements={s:20.0 if j%2==parity else 180.0 for j,s in enumerate(ordered)}
                extra['tie'+str(parity)]=tidy(run(func,args,k,i))
        override=None
        if tidy(run(func,args,k,i))!=result:extra={}
    return result,observed,extra
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + TRACE + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func,args,data['task'],i))", "value,observed,extra=probe(args,data['task'],i)")
    .replace(
        "else:out.append(dict(value=value))", "else:out.append(dict(value=value,events=observed,probe=extra))"
    )
)

TASKS = {f"L5Q{q}" for q in [32, 37, 46, 49, 54, 55, 59, 61, 63]}
