"""SFTS-0 reference plant: SI mechanical model, not a novel transit law.
q1,q2: internal oscillator coordinates [m]; r: relative platform separation [m].
An ideal internal actuator drives q1 without COM force; all r forces have recoil.
"""
from dataclasses import dataclass, asdict, replace
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov

@dataclass(frozen=True)
class Config:
    payload_kg: float = .1
    reaction_kg: float = 1.
    oscillator_kg: float = .01
    f1_hz: float = 4.
    f2_hz: float = 4.2
    damping_ns_m: float = .025
    separation_m: float = .05
    coupling_n_m: float = .4
    length_m: float = .05
    support_n_m: float = 2.
    support_damping_ns_m: float = .05
    drive_n: float = .003
    drive_hz: float = 4.
    q_scale_m: float = .001
    error_scale_m: float = .001
    time_scale_s: float = 1.
    control_force_cap_n: float = .001
    gain_cap: float = 10.
    decay_rate: float = .15
    initial_phase_rad: float = 0.
    duration_s: float = 8.
    sample_dt_s: float = .01
    rtol: float = 1e-9
    atol: float = 1e-12
    policy: str = 'off'  # off, fixed, adaptive
    fixed_gain: float = 3.
    wfb_enabled: bool = True  # diagnostic only

    def validate(self):
        vals=asdict(self)
        for k,v in vals.items():
            if isinstance(v,(int,float)) and not np.isfinite(v): raise ValueError(f'{k} not finite')
        positive=('payload_kg','reaction_kg','oscillator_kg','f1_hz','f2_hz','length_m','separation_m','support_n_m','support_damping_ns_m','q_scale_m','error_scale_m','time_scale_s','duration_s','sample_dt_s','rtol','atol')
        if any(getattr(self,k)<=0 for k in positive): raise ValueError('positive parameters required')
        if any(getattr(self,k)<0 for k in ('damping_ns_m','coupling_n_m','drive_n','drive_hz','control_force_cap_n','gain_cap','decay_rate','fixed_gain')): raise ValueError('nonnegative parameters required')
        if self.policy not in ('off','fixed','adaptive'): raise ValueError('unknown policy')
        if self.coupling_n_m >= self.oscillator_kg*(2*np.pi)**2*self.f1_hz*self.f2_hz: raise ValueError('coupling violates positive quadratic potential')
        if self.sample_dt_s>self.duration_s or self.duration_s/self.sample_dt_s>200000: raise ValueError('invalid output grid')


def hybridization(u, phase_weight=.2, epsilon=1e-6):
    """Lumped classical surrogate of the WFB six-term functional. Not a quantum state."""
    u=np.asarray(u,complex); q=np.abs(u)**2
    if epsilon<=0 or not np.all(np.isfinite(u)): raise ValueError('invalid WFB state')
    pair=sum(q[i]*q[j] for i in range(len(q)) for j in range(i+1,len(q)))
    phase=sum(np.real(np.conj(u[i])*u[j]) for i in range(len(q)) for j in range(i+1,len(q)))
    with np.errstate(over='raise',invalid='raise'):
        return float(q.sum()+.05*(q*q).sum()+.05*(np.sinh(np.sqrt(q+epsilon))-np.sinh(np.sqrt(epsilon))).sum()+.01*(q*np.log(q+epsilon)).sum()+.02*pair+phase_weight*phase)

class Plant:
    def __init__(self,c):
        c.validate(); self.c=c
        self.mu=c.payload_kg*c.reaction_kg/(c.payload_kg+c.reaction_kg)
        self.w=np.array([2*np.pi*c.f1_hz,2*np.pi*c.f2_hz]); self.k=c.oscillator_kg*self.w**2
        T=c.time_scale_s
        self.A=np.array([[0.,1.],[-c.support_n_m*T*T/self.mu,-c.support_damping_ns_m*T/self.mu]])
        self.P=solve_continuous_lyapunov(self.A.T,-np.eye(2))
        if np.min(np.linalg.eigvalsh(self.P))<=0: raise ValueError('invalid Lyapunov metric')
        self.force_scale=self.mu*c.error_scale_m/T**2
    def coupling(self,r):
        k=self.c.coupling_n_m*np.exp(-.5*(r/self.c.length_m)**2)
        return k,-k*r/self.c.length_m**2
    def control(self,r,vr,fc):
        c=self.c; e=np.array([(r-c.separation_m)/c.error_scale_m,vr*c.time_scale_s/c.error_scale_m])
        b=float((self.P@e)[1]); V=float(.5*e@self.P@e)
        drift=self.A@e+np.array([0.,fc/self.force_scale]); A=float(e@self.P@drift)
        req=max(0.,A+2*c.decay_rate*V)
        kreq=req/b**2 if abs(b)>1e-14 else (0. if req<1e-14 else np.inf)
        gain=0. if c.policy=='off' else min(c.gain_cap,c.fixed_gain if c.policy=='fixed' else kreq)
        f=float(np.clip(-gain*b*self.force_scale,-c.control_force_cap_n,c.control_force_cap_n))
        residual=A+b*f/self.force_scale+2*c.decay_rate*V
        return f,V,residual,kreq
    def observables(self,t,y):
        c=self.c; q=y[:2]; v=y[2:4]; r,vr=y[4:6]; k,kp=self.coupling(r)
        fc=-kp*q[0]*q[1]
        fctrl,V,res,kreq=self.control(r,vr,fc)
        drive=c.drive_n*np.sin(2*np.pi*c.drive_hz*t)
        loss=c.damping_ns_m*float(v@v)+c.support_damping_ns_m*vr**2
        E=.5*c.oscillator_kg*float(v@v)+.5*float(self.k@(q*q))+k*q[0]*q[1]+.5*self.mu*vr**2+.5*c.support_n_m*(r-c.separation_m)**2
        ftotal=fc-c.support_n_m*(r-c.separation_m)-c.support_damping_ns_m*vr+fctrl
        u=(q+1j*v/self.w)/c.q_scale_m
        bridge=hybridization(u)*np.sin(2*np.pi*c.drive_hz*t) if c.wfb_enabled else 0.
        return E,fc,ftotal,fctrl,V,res,kreq,drive,loss,bridge
    def rhs(self,t,y):
        c=self.c; q=y[:2]; v=y[2:4]; r,vr=y[4:6]; k,kp=self.coupling(r); fc=-kp*q[0]*q[1]
        # Diagnostic is never evaluated in the dynamics.
        ctrl,_,_,_=self.control(r,vr,fc)
        drive=c.drive_n*np.sin(2*np.pi*c.drive_hz*t)
        a=(-self.k*q-k*q[::-1]-c.damping_ns_m*v+np.array([drive,0.]))/c.oscillator_kg
        ftotal=fc-c.support_n_m*(r-c.separation_m)-c.support_damping_ns_m*vr+ctrl
        pd=drive*v[0]; pc=ctrl*vr; loss=c.damping_ns_m*float(v@v)+c.support_damping_ns_m*vr**2
        return np.r_[v,a,vr,ftotal/self.mu,pd,pc,loss,max(pd,0)+max(pc,0)]
    def run(self):
        c=self.c; ph=c.initial_phase_rad
        y0=np.array([c.q_scale_m,c.q_scale_m*np.cos(ph),0.,-self.w[1]*c.q_scale_m*np.sin(ph),c.separation_m,0.,0.,0.,0.,0.])
        times=np.linspace(0,c.duration_s,int(np.ceil(c.duration_s/c.sample_dt_s))+1)
        sol=solve_ivp(self.rhs,(0,c.duration_s),y0,t_eval=times,method='DOP853',rtol=c.rtol,atol=c.atol,max_step=1/(24*max(c.f1_hz,c.f2_hz,c.drive_hz)))
        if not sol.success or not np.isfinite(sol.y).all(): raise RuntimeError(sol.message)
        y=sol.y.T; obs=np.array([self.observables(t,s) for t,s in zip(times,y)])
        E,fc,ftotal,ctrl,V,res,kreq,drive,loss,bridge=obs.T
        disp=y[:,4]-c.separation_m; mp=c.payload_kg; mr=c.reaction_kg
        xp=mr/(mp+mr)*disp; xr=-mp/(mp+mr)*disp
        vp=mr/(mp+mr)*y[:,5]; vr=-mp/(mp+mr)*y[:,5]
        momentum=mp*vp+mr*vr  # algebraic reconstruction, not independent measurement
        ledger=E-E[0]-y[:,6]-y[:,7]+y[:,8]
        output=dict(time_s=times,q1_m=y[:,0],q2_m=y[:,1],separation_m=y[:,4],payload_displacement_m=xp,reaction_displacement_m=xr,force_coupling_n=fc,force_payload_n=ftotal,force_reaction_n=-ftotal,control_force_n=ctrl,drive_force_n=drive,energy_j=E,drive_work_j=y[:,6],control_work_j=y[:,7],dissipated_j=y[:,8],positive_actuator_work_j=y[:,9],energy_residual_j=ledger,total_momentum_kg_m_s=momentum,wfb_diagnostic=bridge,lyapunov_v=V,certificate_residual=res,required_gain=kreq)
        metrics=dict(model='conventional_local_coupling',policy=c.policy,peak_payload_displacement_m=float(np.max(np.abs(xp))),rms_payload_displacement_m=float(np.sqrt(np.mean(xp*xp))),final_payload_displacement_m=float(xp[-1]),peak_coupling_force_n=float(np.max(np.abs(fc))),max_energy_residual_j=float(np.max(np.abs(ledger))),max_reconstructed_momentum_residual=float(np.max(np.abs(momentum))),positive_actuator_work_j=float(y[-1,9]),squared_control_effort_n2_s=float(np.trapezoid(ctrl*ctrl,times)),certificate_violations_sampled=int(np.sum(res>1e-10)),peak_control_force_n=float(np.max(np.abs(ctrl))),numerical_only=True)
        return output,metrics
