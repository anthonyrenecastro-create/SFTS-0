"""Virtual CQEB energy-budget calculator. No real power control or hardware interface."""
from dataclasses import dataclass
import math
@dataclass(frozen=True)
class PulseBudget:
    charge_w: float=1.
    peak_w: float=10.
    duration_s: float=.1
    charge_eff: float=.9
    discharge_eff: float=8/9
    usable_capacity_j: float=2.
    cooling_s: float=1.
    def calculate(self):
        vals=(self.charge_w,self.peak_w,self.duration_s,self.charge_eff,self.discharge_eff,self.usable_capacity_j,self.cooling_s)
        if not all(math.isfinite(v) for v in vals) or min(vals[:-1])<=0 or self.cooling_s<0 or max(self.charge_eff,self.discharge_eff)>1: raise ValueError('invalid budget')
        delivered=self.peak_w*self.duration_s; stored=delivered/self.discharge_eff
        if stored>self.usable_capacity_j: raise ValueError('insufficient usable storage: reject pulse')
        source=stored/self.charge_eff; recharge=source/self.charge_w
        period=recharge+self.duration_s+self.cooling_s  # sequential, conservative
        return dict(delivered_j=delivered,internal_usable_j=stored,source_j=source,loss_j=source-delivered,recharge_s=recharge,cycle_s=period,average_delivered_w=delivered/period,duty_cycle=self.duration_s/period,simulation_only=True)
