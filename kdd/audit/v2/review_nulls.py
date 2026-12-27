"""Trace null returns in a separate isolated replay. No score, output or label is modified."""


from audit.v2 import review_outputs as base
from audit.v2.review_service import encode

# Observe actual handler entry, including bare except and absent "as e".
# No boolean condition or return expression is evaluated a second time.
INSTRUMENT = r"""
import re
events=[]
exit_info={}
def error_info(e,handler):
    typ=type(e).__name__[:80]
    try:msg=str(e).replace(folder,'<temporary directory>')
    except BaseException:msg='<error message unavailable>'
    msg=re.sub(r'/Users/[^/\s]+','~',msg)
    msg=re.sub(r'sk-[A-Za-z0-9_-]{14,}','<redacted>',msg)
    tb=e.__traceback__
    origin=[]
    while tb:
        if tb.tb_frame.f_code.co_filename=='<candidate>':
            origin.append(tb.tb_lineno)
        tb=tb.tb_next
    return dict(type=typ,message=msg[:700]+('…' if len(msg)>700 else ''),
                line=origin[-1] if origin else 0,handler=handler)
def on_catch(line):
    e=sys.exception()
    if e is not None:
        item=error_info(e,line)
        if events and events[-1][0]==item:
            events[-1][1]+=1
        else:
            events.append([item,1])
            if len(events)>3:events.pop(0)
def on_exit(x,line,kind,handler,branch,scope):
    name=sys._getframe(1).f_code.co_name
    if name=='level_function':
        e=sys.exception()
        exit_info.clear()
        exit_info.update(kind=kind,line=line,branch=branch,handler=handler,scope=scope)
        if e is not None:
            if handler:
                exit_info['direct']=error_info(e,handler)
            elif scope=='finally':
                exit_info['suppressed']=error_info(e,0)
    return x
def expr(name,args,loc):
    return ast.copy_location(ast.Call(func=ast.Name(id=name,ctx=ast.Load()),args=args,keywords=[]),loc)
class Observe(ast.NodeTransformer):
    def __init__(self):
        self.branch=('',0)
        self.handler=0
        self.scope=''
    def block(self,body,branch=None,handler=None,scope=None):
        old=(self.branch,self.handler,self.scope)
        if branch is not None:self.branch=branch
        if handler is not None:self.handler=handler
        if scope is not None:self.scope=scope
        try:return [self.visit(stmt) for stmt in body]
        finally:self.branch,self.handler,self.scope=old
    def visit_FunctionDef(self,node):
        node.body=self.block(node.body,('',0),0,'')
        if node.name=='level_function':
            last=node.body[-1]
            call=expr('_mvb_null_exit',[ast.Constant(v) for v in (None,node.end_lineno,'implicit',0,('',0),'')],last)
            node.body.append(ast.copy_location(ast.Expr(value=call),last))
        return node
    def visit_AsyncFunctionDef(self,node):return node
    def visit_ExceptHandler(self,node):
        body=self.block(node.body,('',0),node.lineno,'except')
        node.body=[ast.copy_location(ast.Expr(value=expr('_mvb_null_catch',[ast.Constant(node.lineno)],body[0])),body[0])]+body
        return node
    def visit_Try(self,node):
        node.body=self.block(node.body,scope='try')
        node.handlers=[self.visit(h) for h in node.handlers]
        node.orelse=self.block(node.orelse,scope='try_else')
        node.finalbody=self.block(node.finalbody,scope='finally')
        return node
    visit_TryStar=visit_Try
    def visit_If(self,node):
        node.body=self.block(node.body,('if',node.lineno))
        node.orelse=self.block(node.orelse,('else',node.lineno))
        return node
    def visit_Return(self,node):
        x=node.value
        reason='bare' if x is None else 'none' if isinstance(x,ast.Constant) and x.value is None else 'expression'
        node.value=expr('_mvb_null_exit',[x or ast.Constant(None)]+[ast.Constant(z) for z in (node.lineno,reason,self.handler,self.branch,self.scope)],node)
        return node
space['_mvb_null_exit']=on_exit
space['_mvb_null_catch']=on_catch
def traced(f,args,k,i):
    exit_info.clear()
    events.clear()
    return run(f,args,k,i)
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + INSTRUMENT + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func,args,data", "value=tidy(traced(func,args,data")
    .replace(
        "else:out.append(dict(value=value))",
        "else:out.append(dict(value=value,diag=dict(exit_info,events=list(events))))",
    )
)


def contains_null(x):
    if x is None:
        return True
    if isinstance(x, (list, dict)):
        return any(contains_null(v) for v in (x if isinstance(x, list) else x.values()))
    return False


def want(row):
    return "cause" not in row and "value" in row and contains_null(row["value"])


def diagnostic(old, new, offset=0):
    missing = {"kind": "unverified"}
    if "value" not in new or encode(new["value"]) != encode(old["value"]):
        return missing
    d = new.get("diag", {})
    if not isinstance(d, dict) or d.get("kind") not in ("bare", "none", "implicit", "expression"):
        return missing

    def line(n):
        if type(n) is not int or not 0 <= n <= 200000:
            raise ValueError()
        return n + offset if n else 0

    def error(z):
        return dict(
            line=line(z["line"]),
            handler=line(z["handler"]),
            type=str(z["type"])[:80],
            message=str(z["message"])[:701],
        )

    try:
        kind = d["kind"]
        if old["value"] is not None:
            kind = "nested"
        elif d.get("direct"):
            kind = "caught"
        elif d.get("suppressed"):
            kind = "suppressed"
        result = dict(kind=kind, line=line(d["line"]), mode=d["kind"])
        if d.get("scope") in ("try", "except", "finally", "try_else"):
            result["scope"] = d["scope"]
        if d["branch"][0] in ("if", "else"):
            result["branch"] = [d["branch"][0], line(d["branch"][1])]
        if d.get("direct") or d.get("suppressed"):
            result["error"] = error(d.get("direct") or d["suppressed"])
        seen = []
        for evt, count in d.get("events", [])[-3:]:
            err = error(evt)
            if err != result.get("error"):
                seen.append(dict(err, count=min(int(count), 10**8)))
        if seen:
            result["earlier"] = seen
        return result
    except (ValueError, TypeError, KeyError, IndexError, OverflowError):
        return missing


def check():
    base.check()
    src = """def level_function(x):
    if x == 4:
        return
    if x == 3:
        return None
    try:
        n = 1 / x
        if x == 7: raise LookupError('quiet error')
    except ZeroDivisionError:
        return None
    except:
        pass
    if x == 7: return None
    if x == 6: return {}.get('key')
    if x == 8: return {'a': None}
"""
    rows = base.execute("test", src, [(x,) for x in (0, 3, 4, 5, 6, 7, 8)], worker=WORKER)
    obs = [diagnostic(r, r, 2) for r in rows]
    assert [r["kind"] for r in obs] == [
        "caught",
        "none",
        "bare",
        "implicit",
        "expression",
        "none",
        "nested",
    ], obs
    assert obs[0]["error"] == dict(type="ZeroDivisionError", message="division by zero", line=9, handler=11)
    assert obs[5]["earlier"][0]["message"] == "quiet error"
    assert diagnostic(rows[0], dict(value=2)) == dict(kind="unverified")
    src2 = "def helper():\n raise ValueError('bad value')\ndef level_function(x):\n try:\n  helper()\n finally:\n  return None"
    r = base.execute("test", src2, [(1,)], worker=WORKER)[0]
    assert diagnostic(r, r)["kind"] == "suppressed" and diagnostic(r, r)["error"]["line"] == 2
    print("Null controls passed", flush=True)
