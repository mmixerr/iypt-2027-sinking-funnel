"""IYPT 07, V3. Python 3.9+, стандартная библиотека. Только собственный расчёт.
python -B repro.py          сверяет результат с соседним results.csv
python -B repro.py --csv    печатает таблицу в stdout, файлов не меняет
python -B repro.py --v2 ../model.py   дополнительно сверяет с локальной копией V2.
"""
import argparse, csv, math, sys
from pathlib import Path
from math import pi, sqrt, log
R,H,m,rho,g,L,nu,kappa=.05,.06,.055,1000.,9.81,.12,1.e-6,1/.62**2
c=pi*(R/H)**2/3
cap=c*H**3
stock=cap-m/rho
q=.8
V0=q*stock
z0=((m/rho+V0)/c)**(1/3)
y0=(V0/c)**(1/3)
mass=m+rho*V0
M=1.4*mass
K=rho*g*3*c*z0**2
a0=.002
S=pi*a0*a0
res=8*nu*L/a0**2

def speed(head,a):
    r=8*nu*L/a**2
    return 2*g*head/(r+sqrt(r*r+2*kappa*g*abs(head)))
def fill(a,n=1024):
    # Интеграл по внутренней высоте методом Симпсона, вместо квадратуры V2.
    dy=(stock/c)**(1/3)/n
    t=0
    for i in range(n+1):
        y=i*dy
        z=(m/rho/c+y**3)**(1/3)
        w=1 if i in (0,n) else (4 if i%2 else 2)
        t+=w*3*c*y*y/(pi*a*a*speed(z-y,a))
    return t*dy/3

def barrier(z):
    x=z-z0
    return rho*g*c*(1.5*z0*z0*x*x+z0*x**3+x**4/4)
def analytic(target=H,M_eff=M):
    return sqrt(2*barrier(target)/M_eff)
def run(v0,b=.24,flow=False,dt=.0002,extra=0.,Mratio=1.4):
    # Старт на равновесной осадке с ненулевой скоростью вниз.
    # Остановка на первом касании или при первой смене знака скорости.
    def rhs(s):
        z,v,V,u=s
        mw=m+rho*V
        y=(V/c)**(1/3)
        acc=(g*(mw-rho*c*z**3)-b*v)/(Mratio*mw)
        du=(g*(z-y)+(L+y)*acc-res*u-.5*kappa*u*abs(u))/L if flow else 0
        return (v,acc,S*u if flow else 0.,du)
    def step(s,k,h):
        return tuple(v+h*dv for v,dv in zip(s,k))
    s=(z0,v0,V0,speed(z0-y0,a0) if flow else 0.)
    for j in range(int(.4/dt)):
        k1=rhs(s)
        k2=rhs(step(s,k1,dt/2))
        k3=rhs(step(s,k2,dt/2))
        k4=rhs(step(s,k3,dt))
        t=step(s,tuple((a+2*b1+2*d+e)/6 for a,b1,d,e in zip(k1,k2,k3,k4)),dt)
        hit=t[0]+extra>=H
        if hit or t[1]<=0:
            f=(H-extra-s[0])/(t[0]-s[0]) if hit else s[1]/(s[1]-t[1])
            z,v,V,u=(a+f*(b1-a) for a,b1 in zip(s,t))
            return hit,(j+f)*dt,z,(V-V0)*1e6
        s=t
    raise AssertionError('Нет события на первом ходе')
def threshold(**kwargs):
    # Ниже скорости дрейфа у открытой воронки может вообще не быть возврата.
    lo,hi=.01,.15
    assert not run(lo,**kwargs)[0] and run(hi,**kwargs)[0]
    for _ in range(26):
        v=(lo+hi)/2
        if run(v,**kwargs)[0]:hi=v
        else:lo=v
    return hi

def result():
    d={}
    # Метры, килограммы, секунды. В таблице единицы задаёт суффикс.
    d.update(q=q,V_ml=V0*1e6,z_mm=z0*1e3,y_mm=y0*1e3,K_N_m=K,M_kg=M,
             clearance_mm=(H-z0)*1e3,E_uJ=barrier(H)*1e6,
             linear_mm_s=sqrt(K/M)*(H-z0)*1000,energy_mm_s=analytic()*1000)
    # Два эквивалентных баланса и независимое разложение GM.
    assert abs(g*(m+rho*V0)-rho*g*c*z0**3)<1e-12
    assert abs(rho*(c*z0**3-V0)-m)<1e-12
    D=c*z0**3
    Iout=pi*(R*z0/H)**4/4
    Iin=pi*(R*y0/H)**4/4
    GM=.75*z0-(m*.018+.75*rho*V0*y0)/mass+(Iout-Iin)/D
    hc=.75*(1+(R/H)**2)*(z0**4-y0**4)/(z0**3-y0**3)
    assert abs(GM-m*(hc-.018)/mass)<1e-14
    d.update(GM_mm=GM*1000,free_surface_loss_mm=Iin/D*1000,GM_locked_mm=(GM+Iin/D)*1000)
    for name,args in [('lossless',dict(b=0)),('closed',{}),('open',dict(flow=True)),
                      ('small_b',dict(b=.12)),('large_b',dict(b=.36)),
                      ('lower_M',dict(Mratio=1.2)),('higher_M',dict(Mratio=1.6)),
                      ('crest_05',dict(extra=.0005)),('trough_05',dict(extra=-.0005))]:
        d[name+'_mm_s']=1000*threshold(**args)
    assert abs(d['lossless_mm_s']-d['energy_mm_s'])<.001
    d['open_fine_mm_s']=1000*threshold(flow=True,dt=.0001)
    assert abs(d['open_mm_s']-d['open_fine_mm_s'])<.001
    for v in [.04,.08]:
        hit,t,z,dV=run(v,flow=True)
        assert hit==(v==.08)
        tag='v'+str(round(v*1000))+'_'
        d[tag+'time_ms']=t*1000
        d[tag+'gap_mm']=(H-z)*1e3
        d[tag+'inflow_ml']=dV
    for a in [1,1.8,2,2.2,3]:
        d['a'+str(a)+'_s']=fill(a/1000)
    assert abs(d['a2_s']-36.771553)<1e-6
    assert abs(fill(a0,512)-fill(a0))<1e-6
    n=log(d['a1.8_s']/d['a2.2_s'])/log(2.2/1.8)
    d['exponent']=n
    for a in [1,2,3]:
        pred=d['a1.8_s']*(1.8/a)**n
        d['pred_a'+str(a)+'_s']=pred
        d['err_a'+str(a)+'_pct']=100*(pred/d['a'+str(a)+'_s']-1)
    return d

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',action='store_true')
    parser.add_argument('--v2',type=Path)
    opt=parser.parse_args()
    d=result()
    if opt.v2:
        import runpy
        sys.dont_write_bytecode=True
        v2=runpy.run_path(str(opt.v2))
        assert abs(v2['duration']()-d['a2_s'])<.00003
        assert abs(v2['gm'](q,.018)*1000-d['GM_mm'])<1e-9
        assert abs(v2['state'](q)[1]*1000-d['z_mm'])<1e-9
    if opt.csv:
        w=csv.writer(sys.stdout,lineterminator='\n')
        w.writerow(['metric','value'])
        for key,x in d.items():w.writerow([key,format(x,'.12g')])
    else:
        with Path(__file__).with_name('results.csv').open(encoding='utf-8-sig') as f:
            saved={r['metric']:float(r['value']) for r in csv.DictReader(f)}
        assert d.keys()==saved.keys()
        for key,x in d.items():
            assert math.isclose(x,saved[key],rel_tol=1e-7,abs_tol=1e-6),key
        print('OK:',len(d),'metrics; v2 comparison:',opt.v2 is not None)

if __name__=='__main__':main()
