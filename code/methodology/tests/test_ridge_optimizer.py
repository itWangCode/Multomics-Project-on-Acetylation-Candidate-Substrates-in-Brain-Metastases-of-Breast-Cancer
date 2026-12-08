"""Independent equivalence against statsmodels' original coordinate solver."""
import sys
from pathlib import Path
import unittest
import numpy as np
from statsmodels.duration.hazard_regression import PHReg
from threadpoolctl import threadpool_limits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from acetylomics.survival import fit_ridge
from acetylomics.stats import cindex


class RidgeObjectiveEquivalence(unittest.TestCase):
    def test_coefficients_objective_predictions_and_direction(self):
        rng=np.random.default_rng(2034)
        x=rng.normal(size=(70,4))
        failure=np.maximum(1,np.round(rng.exponential(np.exp(-x[:,0]+.4*x[:,1]))*12))
        censor=np.maximum(1,np.round(rng.exponential(30,size=70)))
        t=np.minimum(failure,censor);e=(failure<=censor).astype(int)
        with threadpool_limits(limits=1):
            for alpha in (.01,.1,1.,10.):
                scaler,beta=fit_ridge(x,t,e,alpha);z=scaler.transform(x)
                model=PHReg(t,z,status=e,ties="efron")
                # PHReg's installed _init_keys omit ties. Add it explicitly to
                # make coordinate submodels preserve the requested Efron rule.
                model._init_keys=list(model._init_keys)+["ties"]
                reference=model.fit_regularized(alpha=alpha,L1_wt=0,maxiter=2000,cnvrg_tol=1e-11)
                self.assertTrue(reference.converged)
                np.testing.assert_allclose(beta,reference.params,rtol=1e-5,atol=2e-6)
                objective=lambda b:-model.loglike(b)/model.nobs + alpha*np.dot(b,b)/2
                self.assertLess(abs(objective(beta)-objective(reference.params)),1e-10)
                np.testing.assert_allclose(z@beta,z@reference.params,rtol=1e-4,atol=1e-5)
                self.assertEqual(cindex(t,e,z@beta),cindex(t,e,z@reference.params))
                self.assertGreater(cindex(t,e,z@beta),.5)
                self.assertLess(scaler.cox_optimizer_diagnostics_["gradient_infinity_norm"],1e-5)
                # Independent central differences check the analytic full
                # objective gradient, including nobs and L2 normalization.
                step=1e-5
                numeric=np.array([(objective(beta+np.eye(4)[j]*step)-objective(beta-np.eye(4)[j]*step))/(2*step) for j in range(4)])
                analytic=-model.score(beta)/model.nobs + alpha*beta
                np.testing.assert_allclose(analytic,numeric,atol=1e-7,rtol=1e-5)

    def test_original_coordinate_solver_loses_ties_in_installed_version(self):
        rng=np.random.default_rng(9);x=rng.normal(size=(50,3))
        t=rng.integers(1,12,size=50);e=rng.integers(0,2,size=50)
        scaler,beta=fit_ridge(x,t,e,.1);z=scaler.transform(x)
        with threadpool_limits(limits=1):
            old=PHReg(t,z,status=e,ties="efron").fit_regularized(alpha=.1,L1_wt=0,maxiter=2000)
            breslow=PHReg(t,z,status=e,ties="breslow").fit_regularized(alpha=.1,L1_wt=0,maxiter=2000)
        np.testing.assert_allclose(old.params,breslow.params,atol=1e-9)
        self.assertGreater(np.max(np.abs(beta-old.params)),1e-4)

    def test_original_solver_matches_without_time_ties(self):
        rng=np.random.default_rng(42);x=rng.normal(size=(50,3))
        t=rng.uniform(1,20,size=50);e=rng.integers(0,2,size=50)
        scaler,beta=fit_ridge(x,t,e,.1);z=scaler.transform(x)
        with threadpool_limits(limits=1):
            old=PHReg(t,z,status=e,ties="efron").fit_regularized(alpha=.1,L1_wt=0,maxiter=2000,cnvrg_tol=1e-11)
        np.testing.assert_allclose(beta,old.params,atol=2e-6,rtol=1e-5)


if __name__=="__main__":unittest.main()
