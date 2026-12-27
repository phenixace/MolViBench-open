"""Collect actual returned pictures, displayed figures and written files only in the offline child."""

import re

PLOTS = {"L1Q14", "L2Q46", "L2Q47", "L2Q48", "L2Q57", "L4Q66", "L5Q31", "L5Q40", "L5Q62"}
FILES = {"L4Q63", "L4Q64", "L5Q59"}
EXPORTS = {"L2Q28", "L2Q29", "L2Q30"}
REVISION = "artifacts-v1"


def requested(k, src):
    if k in EXPORTS:
        return False  # Dedicated parser, including filename and None metadata.
    return k in PLOTS | FILES or bool(re.search(
        r"\.(?:show|savefig|save|to_csv|write_text|write_bytes|MolTo\w*File)\s*\(|"
        r"\.(?:png|pdf|svg)\b|\bopen\([^\n]*?,\s*['\"][wax]", src, re.I))


# Render PDFs with the local OS renderer, never an active PDF viewer. The worker
# has no access to the network, user files or subprocesses.
HELPERS = r"""
import base64, re
def pdf_pages(buf):
    from PIL import Image
    C=ctypes
    ptr, num, real = C.c_void_p, C.c_size_t, C.c_double
    class Rect(C.Structure):
        _fields_=[(x,real) for x in ('x','y','w','h')]
    cg=C.CDLL('/System/Library/Frameworks/CoreGraphics.framework/CoreGraphics')
    def call(name, ret, types, *args):
        fn=getattr(cg,name)
        fn.restype=ret
        fn.argtypes=types
        return fn(*args)
    provider=call('CGDataProviderCreateWithData',ptr,[ptr,C.c_char_p,num,ptr],None,buf,len(buf),None)
    if not provider:raise ValueError('Cannot read PDF')
    doc=call('CGPDFDocumentCreateWithProvider',ptr,[ptr],provider)
    call('CGDataProviderRelease',None,[ptr],provider)
    if not doc:raise ValueError('Cannot open PDF')
    try:
        n=call('CGPDFDocumentGetNumberOfPages',num,[ptr],doc)
        if not n:raise ValueError('Empty PDF')
        for j in range(1,min(4,n)+1):
            page=call('CGPDFDocumentGetPage',ptr,[ptr,num],doc,j)
            if not page:raise ValueError('Cannot read PDF page')
            box=call('CGPDFPageGetBoxRect',Rect,[ptr,C.c_int],page,1)
            if not (0<box.w<=50000 and 0<box.h<=50000):raise ValueError('Invalid PDF page size')
            scale=min(2,1250/max(box.w,box.h))
            w,h=max(1,round(box.w*scale)),max(1,round(box.h*scale))
            pix=C.create_string_buffer(b'\xff'*(w*h*4))
            cs=call('CGColorSpaceCreateDeviceRGB',ptr,[])
            if not cs:raise ValueError('Cannot initialize RGB color space')
            ctx=call('CGBitmapContextCreate',ptr,[ptr,num,num,num,num,ptr,C.c_uint],pix,w,h,8,w*4,cs,1)
            call('CGColorSpaceRelease',None,[ptr],cs)
            if not ctx:raise ValueError('Cannot create PDF canvas')
            try:
                call('CGContextScaleCTM',None,[ptr,real,real],ctx,scale,scale)
                call('CGContextTranslateCTM',None,[ptr,real,real],ctx,-box.x,-box.y)
                call('CGContextDrawPDFPage',None,[ptr,ptr],ctx,page)
                yield j,n,Image.frombytes('RGBA',(w,h),pix.raw[:w*h*4])
            finally:call('CGContextRelease',None,[ptr],ctx)
    finally:call('CGPDFDocumentRelease',None,[ptr],doc)

media=[]
seen_figs={}
status={}
def attach(item):
    if len(media)>=8 or sum(len(a.get('png',''))+len(a.get('svg','')) for a in media)+len(item.get('png',''))+len(item.get('svg',''))>2300000:
        status['limit']=True
        return
    media.append(item)
    return len(media)
def picture(im,info):
    if im.width*im.height>16000000:raise ValueError('Image exceeds 16 megapixels')
    im=im.convert('RGBA')
    im.thumbnail((1250,1250))
    b=io.BytesIO()
    im.save(b,format='PNG')
    return attach(dict(info,png=base64.b64encode(b.getvalue()).decode('ascii'),size=list(im.size)))
def binary(buf,info):
    from PIL import Image
    if not 0<len(buf)<=3000000:raise ValueError('Empty file or file larger than 3 MB')
    if buf.startswith(b'%PDF-'):
        first=None
        for j,n,im in pdf_pages(buf):
            ref=picture(im,dict(info,kind='PDF',page=j,pages=n))
            first=first or ref
        return first
    if buf.startswith((b'\x89PNG\r\n\x1a\n',b'\xff\xd8\xff',b'GIF8')):
        with Image.open(io.BytesIO(buf),formats=['PNG','JPEG','GIF']) as im:
            return picture(im,dict(info,kind=im.format))
    if re.search(rb'<svg[\s>]',buf[:1500],re.I):
        return attach(dict(info,kind='SVG',svg=buf.decode('utf-8-sig',errors='replace')))
    if info.get('origin')=='file':
        return attach(dict(info,kind='text',text=buf[:8000].decode('utf-8-sig',errors='replace'),partial=len(buf)>8000))
    raise ValueError('Unrecognized binary format')
def figure(fig,origin):
    key=(id(fig),origin)
    if key in seen_figs:return seen_figs[key][0]
    if len(media)>=8:
        status['limit']=True
        return
    b=io.BytesIO()
    fig.savefig(b,format='png',dpi=min(120,1250/max(fig.get_size_inches())))
    ref=binary(b.getvalue(),dict(origin=origin,object='Figure'))
    seen_figs[key]=(ref,fig)
    return ref
def object_preview(x):
    typ=type(x).__name__
    mod=type(x).__module__
    info=dict(origin='return',object=typ)
    try:
        if mod.startswith('matplotlib.') and hasattr(x,'savefig'):
            ref=figure(x,'return')
        elif mod.startswith('matplotlib.') and hasattr(x,'get_figure'):
            ref=figure(x.get_figure(),'return')
        elif mod.startswith('PIL.') and hasattr(x,'size'):
            ref=picture(x,dict(info,kind=x.format or 'PIL'))
        elif isinstance(x,(bytes,bytearray,io.BytesIO)):
            ref=binary(x.getvalue() if isinstance(x,io.BytesIO) else bytes(x),info)
        elif isinstance(x,Path):
            return str(x).replace(folder,'tmpdir')
        elif typ=='Series' and mod.split('.')[0]=='pandas':
            return dict(index=tidy(x.index.tolist(),1),values=tidy(x.tolist(),1),name=str(x.name))
        else:return
        return dict(__preview__=typ,number=ref or 0)
    except Exception as exc:
        return dict(__preview__=typ,error=failure(exc)['error'])
def collect_files(root,skip):
    if root.is_symlink() or not root.resolve().is_relative_to(Path(folder)):return
    for parent,dirs,files in os.walk(root,followlinks=False):
        dirs[:]=[s for s in sorted(dirs) if not s.startswith('.')][:16]
        for name in sorted(files):
            f=Path(parent)/name
            if f==skip or f.is_symlink() or not f.is_file() or not f.resolve().is_relative_to(root):continue
            if len(media)>=8:
                status['limit']=True
                return
            info=dict(origin='file',name=str(f.relative_to(root))[:175],bytes=f.stat().st_size)
            try:
                if not 0<info['bytes']<=3000000:raise ValueError('Empty file or file larger than 3 MB')
                binary(f.read_bytes(),info)
            except Exception as exc:attach(dict(info,error=failure(exc)['error']))
def begin_case(i):
    global media,seen_figs,status
    media,seen_figs,status=[],{},{}
    plt=sys.modules.get('matplotlib.pyplot')
    if plt is not None:plt.close('all')
def install_show():
    if 'matplotlib' not in source and 'pyplot' not in source:return
    import matplotlib.pyplot as plt
    original=plt.show
    def watched(*a,**kw):
        for num in plt.get_fignums()[:8]:
            try:figure(plt.figure(num),'show')
            except Exception as exc:attach(dict(origin='show',error=failure(exc)['error']))
        return original(*a,**kw)
    plt.show=watched
def in_case(func,args,i):
    root=Path(folder)/('art'+str(i))
    root.mkdir()
    library=Path(folder)/('library'+str(i)+'.smi')
    if library.is_file() and not library.is_symlink():
        (root/library.name).write_bytes(library.read_bytes())
    os.chdir(root)
    try:
        v=func(*args)
        status['returned_none']=v is None
        return v
    finally:
        os.chdir(folder)
        collect_files(root,root/library.name)
"""


def prepare(worker):
    # Only change uninstrumented runs. Keep the existing numeric/text payload
    # limit independent of the bounded attachments, including nested figures.
    return (worker
        .replace("class Sink:", HELPERS + "\nclass Sink:")
        .replace("    if depth>12:", """    if isinstance(x,str):return x.replace(folder,'tmpdir')
    if x is not None:
        preview=object_preview(x)
        if preview is not None:return preview
    if depth>12:""")
        .replace('        exec(compile(source,', '        install_show()\n        exec(compile(source,')
        .replace("            try:\n                value=tidy(run(", "            begin_case(i)\n            try:\n                value=tidy(run(")
        .replace("return func(*args)", "return in_case(func,args,i)")
        .replace("        func(str(inp),str(dest))", "        status['returned_none']=func(str(inp),str(dest)) is None\n        status['csv_written']=dest.is_file()")
        .replace("        value=func(str(inp))", "        value=func(str(inp))\n        status['returned_none']=value is None\n        collect_files(root,inp)")
        .replace("            except BaseException as e:out.append(failure(e))",
                 """            except BaseException as e:out.append(failure(e))
            if media:out[-1]['media']=media
            if status:out[-1]['artifact_status']=status"""))
