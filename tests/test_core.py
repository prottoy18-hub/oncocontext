import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2_contingency
from oncocontext.core import bh, fisher, cmh, symmetric_lrt, canonical, deduplicate, classify, cells, CAP


def binary(table):
    a,b=[],[]
    for i in range(2):
        for j in range(2):
            a.extend([i]*table[i][j]);b.extend([j]*table[i][j])
    return np.array(a),np.array(b)


def test_bh_exact_ties_missing():
    np.testing.assert_allclose(bh([.01,.04,.03,.002,.04,np.nan]),[.025,.04,.04,.01,.04,np.nan])
    np.testing.assert_allclose(bh([0,.05,1]),[0,.075,1])
    assert len(bh([]))==0
    with pytest.raises(ValueError): bh([1.01])

@pytest.mark.parametrize('t', [[[40,12],[15,33]],[[5,20],[25,4]],[[33,0],[0,12]]])
def test_symmetric_lrt_g_test(t):
    a,b=binary(t); p,log,flag,pa,pb=symmetric_lrt(a,b,np.empty((len(a),0)))
    expected=chi2_contingency(t,correction=False,lambda_='log-likelihood').pvalue
    assert p==pytest.approx(expected,rel=1e-5,abs=1e-12)
    assert pa==pytest.approx(pb,rel=1e-5,abs=1e-12)
    swapped=symmetric_lrt(b,a,np.empty((len(a),0)))
    assert p==pytest.approx(swapped[0]); assert log==pytest.approx(swapped[1]);assert abs(log)<=CAP


def test_complete_separation():
    a,b=binary([[20,40],[40,0]]); p,log,flag,*_=symmetric_lrt(a,b,np.zeros((len(a),1)))
    assert flag and log==-CAP and p<.001
    assert np.isnan(symmetric_lrt(np.zeros(5),np.ones(5),np.zeros((5,1)))[0])


def test_panel_mask_artifact():
    a,b=binary([[0,50],[50,0]]); c,d=binary([[25,25],[25,25]])
    # noncovered zeros create artificial exclusivity, fully covered samples independent
    assert fisher(np.r_[a,c],np.r_[b,d])[0]<.001
    assert fisher(c,d)[0]==1


def test_simpson_flip():
    a,b=binary([[70,20],[20,10]]); c,d=binary([[10,20],[20,70]])
    # Within-stratum positive association; to produce negative pooled association,
    # contrast opposite marginal prevalence strata instead.
    a,b=binary([[20,70],[1,9]]); c,d=binary([[20,1],[70,9]])
    g=np.repeat(['A','B'],[len(a),len(c)]); x=np.r_[a,c];y=np.r_[b,d]
    assert fisher(x,y)[1]<0 and cmh(x,y,g)[1]>0


def test_patient_deduplication():
    s=pd.DataFrame({'PATIENT_ID':['a','a','b','b'],'SAMPLE_ID':['a2','a1','b2','b1'],'is_primary_rank':[1,0,0,0]})
    assert list(deduplicate(s))==[1,3]

@pytest.mark.parametrize('old,new',[('MLLT4','AFDN'),('LARGE','LARGE1'),('HIST1H2BC','H2BC4'),('PARK2','PRKN'),('CDKN2Ap14ARF','CDKN2A'),('CDKN2Ap16INK4A','CDKN2A')])
def test_alias(old,new):
    assert canonical(old,'0',{})==new
    assert canonical('obsolete', '42',{'42':new})==new


def test_category_boundary():
    from oncocontext.core import LAYERS
    r={l+'_q':.05 for l in LAYERS};r.update({l+'_log2or':1 for l in LAYERS})
    assert classify(r)=='Robust'
    r['burden_q']=np.nextafter(.05,1); assert classify(r)=='Burden-Driven'
    r['burden_q']=np.nextafter(.05,0); assert classify(r)=='Robust'
