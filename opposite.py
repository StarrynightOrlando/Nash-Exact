"""Two opposite gates with a polynomially decodable zero selection.
Detection uses only payoff entries. No family names or expected counts.
"""
from common import *
from shared import unit_system

def test(b,why):
    if not b:raise ValueError(why)
class Opposite:
    def __init__(self,P,Q):
        test(P.reg and Q.reg and {len(P.err),len(Q.err)}=={0,2},'requires two exceptions on the same side')
        paths,self.loops,self.unit,bounded,owner,E=unit_system(P,Q)
        test(len(paths)==2 and all(len(p)==2 for p in paths),'requires two short paths')
        self.d=P.d;self.special={}
        for i,p in enumerate(paths):
            q=paths[1-i]
            test(not E[i][p[0]] and E[i][q[0]]>0,'private cross match not certified')
            self.special[q[0]]=1/E[i][q[0]]
            self.special[p[1]]=self.unit[p[1]]
        self.weights=[]
        for g in self.loops:
            a,b=(sum(row[j] for j in g)for row in E)
            test(a+b==0,'cycle contributions must be opposite')
            self.weights.append(F(a))
        s=math.lcm(*(x.denominator for x in self.weights))
        step=math.gcd(*(int(x*s)for x in self.weights))
        test(not step or step>s,'cycle totals too close for the integral gate test')
        # A stronger check on individual coefficients certifies nondegeneracy
        # against all mixtures, not just isolated equilibrium pairs.
        cc=[j for g in self.loops for j in g]
        den=math.lcm(*(E[0][j].denominator for j in cc))
        delta=math.gcd(*(int(E[0][j]*den)for j in cc))
        self.global_simple=all(E[0][j]+E[1][j]==0 for j in cc)and (not delta or delta>den)
        self.free=[i for i,v in enumerate(self.weights)if not v]
        self.side=0;self.choices=[()]
        for sign in [1,-1]:
            big=sorted((abs(v),i) for i,v in enumerate(self.weights) if v*sign>0)
            small=[(abs(v),i)for i,v in enumerate(self.weights)if v*sign<0]
            if not small:break
            c=sum(v for v,i in big)
            if not big:break
            if len(small)>1 and sum(sorted(v for v,i in small)[:2])<=c:continue
            u=0
            for v,i in big:
                if v<=u:break
                u+=v
            else:
                self.side=sign
                for target,h in small:
                    used=[h];z=target
                    for v,i in reversed(big):
                        if v<=z:z-=v;used.append(i)
                    if z==0:self.choices.append(tuple(used))
                break
        else:raise ValueError('no certified superincreasing direction')
    def count(self):return (len(self.choices)<<(len(self.free)+1))-1
    def at(self,index):
        if not 0<=index<self.count():raise IndexError(index)
        u=index+1;gates=u&1;u>>=1;sel=u>>len(self.free)
        which=list(self.choices[sel])+[i for h,i in enumerate(self.free)if u>>h&1]
        z=[F(0)]*(2*self.d)
        if gates:
            for i,v in self.special.items():z[i]=v
        for i in which:
            for j in self.loops[i]:z[j]=self.unit[j]
        return norm(z[:self.d]),norm(z[self.d:])
    def pairs(self):
        for i in range(self.count()):yield self.at(i)
    def select(self,indices):return self.count(),{i:self.at(i)for i in indices if 0<=i<self.count()}
