"""Force nearly identical gate directions and return to the cube from a corner."""
from check_transfer import near, verify

for d in (2,3,4):
    o=(.5,)*d
    tail=o[2:]
    for eps in (.02,.001,.0001):
        # Both original seeds have a small angular separation about the centre.
        ref=[(.70502,.5+eps)+tail,(.70502,.5-eps)+tail,
             (.70502-eps/5,.5+eps/2)+tail,(.70502-eps/5,.5-eps/2)+tail]
        # The ball radius is midway between the inner and outer radial norms.
        assert near(ref[:2],ref[2])==0 and near(ref[:3],ref[3])==1
        sub=(ref,[0,1,0,1],o,{2,3},[2,3],{0,1,2,3},[0,1])
        kap, size=verify(d,0,sub)
        print(f'd={d}, eps={eps}, kappa={kap:.9g}, points={size}',flush=True)
