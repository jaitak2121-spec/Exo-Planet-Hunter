"""Freeze models on development hosts, then evaluate the held-out host split."""
import argparse
import json
from collections import Counter
from time import perf_counter

import joblib
import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, balanced_accuracy_score, brier_score_loss,
    confusion_matrix, f1_score, precision_recall_curve, precision_score, recall_score, roc_auc_score)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from cosmothon_ml.acquire import BASE, DATA, digest, write
from cosmothon_ml.features import FEATURES

OUT=BASE/"results"
MODELS=BASE/"checkpoints"
FULL=("logistic","forest","boosted")
FAMILIES={"shape":{"shape","depth_ppm","secondary_snr"}, "consistency":{"events","coverage","odd_even","consistency"},
          "noise":{"scatter_ppm","snr","variability_ppm","near_gap_fraction"}}


def load():
    data=pd.read_csv(DATA/"features.csv").sort_values("tic").reset_index(drop=True)
    if not (data.tic.is_unique and data.sha256.is_unique):
        raise ValueError("Repeated stellar host or observation hash")
    for split in ("train","validation","test"):
        if data[data.split==split].label.nunique()<3:
            raise ValueError(f"Missing label subgroup in {split}")
    return data


def truth(data):
    return (data.label=="confirmed").to_numpy(dtype=int)


def score(name,frame,entry):
    if name=="majority":
        return np.full(len(frame),entry["constant"],dtype=float)
    if name=="snr":
        return frame.snr.to_numpy()
    if name=="rules":
        # A ranking statistic with fixed penalties for two common binary signatures.
        return frame.snr.to_numpy()-frame.odd_even.fillna(0).to_numpy()-np.maximum(0,frame.secondary_snr.fillna(0).to_numpy())
    pipe=joblib.load(MODELS/entry["checkpoint"])
    return pipe.predict_proba(frame[entry["features"]])[:,1]


def cutoff(y,values):
    return float(max(np.unique(values),key=lambda t:(f1_score(y,values>=t,zero_division=0),t)))


def train(data):
    MODELS.mkdir(exist_ok=True)
    train,valid=(data[data.split==s] for s in ("train","validation"))
    y,yval=truth(train),truth(valid)
    entries={"majority":dict(constant=int(y.mean()>=.5)), "snr":{}, "rules":{}}
    for name in (*FULL,*(f"logistic_without_{key}" for key in FAMILIES)):
        columns=[x for x in FEATURES if x not in FAMILIES.get(name.removeprefix("logistic_without_"),set())]
        if name=="forest":
            estimator=RandomForestClassifier(n_estimators=200,min_samples_leaf=4,max_features="sqrt",class_weight="balanced",random_state=2026,n_jobs=1)
        elif name=="boosted":
            estimator=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=7,min_samples_leaf=8,l2_regularization=1.,
                learning_rate=.05,class_weight="balanced",random_state=2026)
        else:
            estimator=LogisticRegression(C=1.,class_weight="balanced",max_iter=1000,random_state=2026)
        pipe=make_pipeline(SimpleImputer(strategy="median",add_indicator=True),StandardScaler(),estimator)
        start=perf_counter()
        pipe.fit(train[columns],y)
        seconds=perf_counter()-start
        checkpoint=f"{name}.joblib"
        joblib.dump(pipe,MODELS/checkpoint,compress=3)
        entries[name]=dict(features=columns,checkpoint=checkpoint,sha256=digest(MODELS/checkpoint),
            estimator=estimator.__class__.__name__,parameters=estimator.get_params(),fit_seconds=seconds)
    for name,entry in entries.items():
        values=score(name,valid,entry)
        entry["threshold"]=.5 if name=="majority" else cutoff(yval,values)
        entry["validation_ap"]=average_precision_score(yval,values)
        entry["validation_f1"]=f1_score(yval,values>=entry["threshold"],zero_division=0)
    best=max(FULL,key=lambda k:entries[k]["validation_ap"])
    write(OUT/"frozen.json",dict(selected=best,abstention_margin=.1,
        feature_digest=digest(DATA/"features.csv"), manifest_digest=digest(DATA/"manifest.json"),models=entries))
    print("Validation selected",best,flush=True)


def metrics(y,values,positive):
    tn,fp,fn,tp=confusion_matrix(y,positive,labels=[0,1]).ravel()
    return dict(precision=precision_score(y,positive,zero_division=0),recall=recall_score(y,positive,zero_division=0),
        f1=f1_score(y,positive,zero_division=0),balanced_accuracy=balanced_accuracy_score(y,positive),
        roc_auc=roc_auc_score(y,values),pr_auc_average_precision=average_precision_score(y,values),
        false_positive_rate=float(fp/(fp+tn)),confusion=[[int(tn),int(fp)],[int(fn),int(tp)]])


def evaluate(data):
    protocol=json.loads((OUT/"frozen.json").read_text())
    if protocol["feature_digest"]!=digest(DATA/"features.csv") or protocol["manifest_digest"]!=digest(DATA/"manifest.json"):
        raise ValueError("Frozen inputs differ")
    test=data[data.split=="test"].copy()
    y=truth(test)
    rng=np.random.default_rng(2026)
    draws=rng.integers(0,len(y),size=(2000,len(y)))
    draws=draws[(y[draws].min(axis=1)!=y[draws].max(axis=1))]
    reports={}
    for name,entry in protocol["models"].items():
        if "checkpoint" in entry and digest(MODELS/entry["checkpoint"])!=entry["sha256"]:
            raise ValueError("Frozen checkpoint changed")
        values=score(name,test,entry)
        pred=values>=entry["threshold"]
        report=metrics(y,values,pred)
        test[name+"_score"]=values
        test[name+"_pred"]=pred.astype(int)
        for k in ("f1","balanced_accuracy","pr_auc_average_precision"):
            if k=="f1":
                samples=np.array([f1_score(y[i],pred[i],zero_division=0) for i in draws])
            elif k=="balanced_accuracy":
                samples=np.array([balanced_accuracy_score(y[i],pred[i]) for i in draws])
            else:
                samples=np.array([average_precision_score(y[i],values[i]) for i in draws])
            report[k+"_95"]=np.percentile(samples,[2.5,97.5]).tolist()
        slices={"confirmed":test.label=="confirmed","FP":test.label=="FP","FA":test.label=="FA",
                "weak":test.depth_ppm.abs()<1000,"near_gap":test.near_gap_fraction>0,
                "multi_confirmed":test.confirmed_host_count>1}
        report["slices"]={k:dict(n=int(m.sum()),positives=int(y[m].sum()),
            correct=int((y[m]==pred[m]).sum()),predicted_positive=int(pred[m].sum())) for k,m in slices.items()}
        if name not in ("snr","rules"):
            fraction, mean=calibration_curve(y,values,n_bins=5,strategy="uniform")
            report.update(brier=brier_score_loss(y,values),calibration=dict(fraction=fraction.tolist(),mean=mean.tolist()))
        reports[name]=report
    counts={k:dict(Counter(f.label)) for k,f in data.groupby("split")}
    selected=protocol["selected"]
    confidence=(test[selected+"_score"]-protocol["models"][selected]["threshold"]).abs()>.1
    test["resolved"]=confidence
    test.to_csv(OUT/"predictions.csv",index=False,lineterminator="\n")
    write(OUT/"evaluation.json",dict(split_counts=counts,selected=selected,results=reports,
          test_hosts=len(test),bootstrap_draws=len(draws),resolved=int(confidence.sum()),
          resolved_correct=int((truth(test[confidence])==test.loc[confidence,selected+"_pred"]).sum())))
    print("Held out",len(test),"hosts",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["train","evaluate"])
    stage=parser.parse_args().stage
    (train if stage=="train" else evaluate)(load())
