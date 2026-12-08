"""Rebuild COAD KM figures from actual locked predictions in shared vector style."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.duration.survfunc import SurvfuncRight
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/methodology/src"))
from acetylomics.plotting import apply_style,save_figure,SOFT_PALETTE


def main():
    apply_style()
    out=ROOT/"results/coad/validation"
    risks=pd.read_csv(out/"coad_riskscores.csv")
    metrics=pd.read_csv(out/"coad_validation_metrics.csv").set_index("cohort")
    for cohort,data in risks.groupby("cohort",sort=False):
        fig,ax=plt.subplots(figsize=(7.2,5.6))
        for label,color in zip(("Low","High"),SOFT_PALETTE):
            d=data[data.group_cohort_median.eq(label)]
            sf=SurvfuncRight(d.time_months.to_numpy(),d.event.to_numpy())
            # Survival remains constant after the final event through the
            # final censored follow-up; censor marks must remain on the curve.
            end=float(d.time_months.max())
            t=np.r_[0,sf.surv_times,end];y=np.r_[1,sf.surv_prob,sf.surv_prob[-1]];se=np.r_[0,sf.surv_prob_se,sf.surv_prob_se[-1]]
            ax.step(t,y,where="post",color=color,lw=1.8,label=f"{label}: n={len(d)}, events={int(d.event.sum())}")
            ax.fill_between(t,np.maximum(0,y-1.96*se),np.minimum(1,y+1.96*se),step="post",color=color,alpha=.12,lw=0)
            cens=d.loc[d.event.eq(0),"time_months"].to_numpy()
            ix=np.searchsorted(sf.surv_times,cens,side="right")
            ax.plot(cens,np.r_[1,sf.surv_prob][ix],"+",color=color,ms=4,mew=.7)
        m=metrics.loc[cohort]
        role={"apparent_training":"Apparent training", "nested_internal_validation":"Nested internal validation",
              "external_no_model_selection":"Independent external evaluation"}[m.role]
        ax.set(xlabel="Time (months; inherited clinical metadata)",ylabel="Overall survival",ylim=(0,1.03),xlim=(0,None))
        ax.set_title(f"{cohort.replace('_',' ')} | {role}",pad=18)
        ax.text(.02,.04,f"C-index {m.C_index:.3f} (95% CI {m.CI_lower:.3f}-{m.CI_upper:.3f})\nExploratory cohort-median groups",transform=ax.transAxes,fontsize=9)
        ax.legend(loc="upper right",frameon=False)
        fig.tight_layout();save_figure(fig,out/f"coad_KM_{cohort}.png");plt.close(fig)
    print(f"Exported {metrics.shape[0]} COAD KM figures as PNG/PDF/SVG")


if __name__=="__main__":main()
