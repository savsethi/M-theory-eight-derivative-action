from read import *
def curvature(i,j,k,l):
 return {(a,b,c,d):s*t for a,b,s in ((i,j,1),(j,i,-1)) for c,d,t in ((k,l,1),(l,k,-1))}
def check():
 data={r['id']:r for r in records()}
 assert len(data)==1615
 assert not any(density({},{():{}},{},{}).values())
 jet={():{(1,2,3,4):1}}
 R=curvature(1,2,1,2)
 names=[i for i,x in data.items() if x['sector'] in ('R2G4','R3G2')]+['G8_000']
 t=density(R,jet,{},{},names)
 assert sum(t[i] for i in t if i.startswith('R3G2'))==Q(-68,9)
 assert sum(t[i] for i in t if i.startswith('R2G4'))==Q(901,4)
 assert t['G8_000']==Q(data['G8_000']['coefficient'])*24**4
 R=curvature(0,2,1,3)
 d={(0,):{(0,1,2,3):2},(1,):{(4,5,6,7):3},(2,):{(3,8,9,10):Q(-1,2)}}
 assert density(R,d,{},{},['quartic_000'])['quartic_000']==-32
 d[(0,)][0,1,2,3]*=-1
 assert density(R,d,{},{},['quartic_000'])['quartic_000']==32
 e=curvature(1,2,3,4)|curvature(1,2,3,5)
 J={():{(3,4,5,6):1,(7,8,9,10):1},(5,):{(0,1,2,4):1}}
 a=density(e,J,{},{},['R2G3_000'])['R2G3_000']
 # 2 orders of (1,2), two orders of undifferentiated blades, minus from moving 4.
 assert a==Q(-11,6)*2*2*(-1),a
 J[(5,)]=dict.fromkeys(J[(5,)],-1)
 assert density(e,J,{},{},['R2G3_000'])['R2G3_000']==-a
 print('1615 records, zero, paired -68/9 and 901/4, octic, odd ±32, exterior ±22/3')
if __name__=='__main__':check()
