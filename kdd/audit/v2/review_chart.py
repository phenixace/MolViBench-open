"""Inspect actual plotted series in the isolated replay. Require identical returned data and PNG."""


from audit.v2 import review_outputs as base
from audit.v2 import review_media

CAPTURE = r"""
    if origin=='return':
        try:
            import numpy as np
            import matplotlib.collections as mc
            series=[]
            for ax in fig.axes:
                if not ax.get_visible(): continue
                for obj in [*ax.images,*ax.collections]:
                    if not obj.get_visible() or obj.get_alpha()==0:continue
                    if isinstance(obj,mc.PathCollection):
                        data1=np.asarray(obj.get_offsets(),dtype=float)
                        if 1<=len(data1)<=80 and data1.ndim==2 and np.isfinite(data1).all():
                            series.append(['points',data1.tolist()])
                    elif hasattr(obj,'get_extent'):
                        arr=np.asarray(obj.get_array(), dtype=float)
                        if 0<arr.size<=1600 and arr.ndim==2 and np.isfinite(arr).all():
                            l,r,b,t=obj.get_extent()
                            y=np.linspace(t,b,len(arr)+1) if obj.origin=='upper' else np.linspace(b,t,len(arr)+1)
                            xy=ax.transData.transform(np.column_stack((np.repeat(l,len(y)),y)))
                            x=np.linspace(l,r,arr.shape[1]+1)
                            xs=ax.transData.transform(np.column_stack((x,np.repeat(b,len(x)))))
                            series.append(['image',arr.tolist(),xy[:,1].round(3).tolist(),xs[:,0].round(3).tolist()])
            if series:status.setdefault('series',[]).append(series)
        except Exception:pass
"""
WORKER = review_media.prepare(base.WORKER).replace(
    "    seen_figs[key]=(ref,fig)", CAPTURE + "\n    seen_figs[key]=(ref,fig)"
)
