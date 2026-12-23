"""Audit conditional multi-instrument results and compare identical keys."""
from pathlib import Path
import pandas as pd
import numpy as np
base=Path("validation_387a0b8/multi")


def pair(table,keys):
    a,b=[pd.read_csv(x/(table+".csv")).set_index(keys,verify_integrity=True)
         for x in (Path("results_multi"),base)]
    assert a.index.symmetric_difference(b.index).empty
    return a,b.reindex(a.index)


if __name__=="__main__":
    a,b=pair("timing",["pid"])
    x,y=[d.filter(regex="_loio_p$").stack() for d in (a,b)]
    x,y=x.align(y,join="inner")
    print("timing",len(a),len(x),"cleared",sum((x<.01)&(y>=.01)),"added",sum((x>=.01)&(y<.01)))
    a,b=pair("moon_limits",["pid","A"])
    m=pd.DataFrame(dict(previous=a.mass_excluded,current=b.mass_excluded.where(b.mass_testable),
                        old_limit=a.M_lim_me,new_limit=b.M_lim_me,fit=b.M_fit_me))
    print("mass",len(a),pd.crosstab(m.previous,m.current.fillna("unknown")))
    m.to_csv(base/"comparison.csv")
    if (base/"replication.csv").exists():
        a,b=pair("replication",["pid","A","B","variant"])
        print("replication",len(a),b.status.value_counts().to_dict())
        print(pd.crosstab(a.verdict.fillna("NA"),b.verdict.fillna("NA")))
