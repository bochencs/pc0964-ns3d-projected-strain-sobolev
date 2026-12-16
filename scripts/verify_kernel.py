import numpy as np
from numpy.polynomial.legendre import leggauss
pi=np.pi
bound=(2/(27*pi**4))**(1/6)
eye=np.eye(3)
basis=np.array([np.diag(row) for row in eye]+[(np.outer(row,col)+np.outer(col,row))/np.sqrt(2) for row,col in zip(eye,np.roll(eye,1,axis=0))])
def symbol(normal):
    vec=np.einsum('bij,nj->nbi',basis,normal)
    scalar=np.einsum('nbi,ni->nb',vec,normal)
    return 2*(vec@vec.transpose(0,2,1)-scalar[:,:,None]*scalar[:,None,:])
angle=np.arange(16)*pi/8
ring=np.stack([np.cos(angle),np.sin(angle),angle*0],1)
target=symbol(ring).mean(0)
spectrum = np.linalg.eigvalsh(target)
print('spectrum', spectrum)
assert np.allclose(spectrum, [0, 0, .5, .5, .5, .5], atol=1e-14, rtol=0)
lat,weight=leggauss(320)
directions=(ring[None]*np.sqrt(1-lat[:,None,None]**2)+lat[:,None,None]*eye[2]).reshape(-1,3)
angular=symbol(directions).reshape(len(lat),len(angle),6,6).mean(1)
nodes,weights=leggauss(288)
previous_error = 1.
for width in [.08,.04,.02,.01]:
    radius=(nodes+1)*3.5/width
    radial=np.cos(np.outer(lat,radius))@(weights*3.5/width*np.exp(-(width*radius)**2))
    matrix=np.einsum('t,tij->ij',weight*radial,angular)*2*pi/(2*pi)**3
    error = np.linalg.norm(4*pi*matrix-target,2)
    print('kernel',width,error)
    assert error < previous_error
    previous_error = error
assert previous_error < .00061
for count in [80,160]:
    nodes,weights=leggauss(count)
    rad=(1+nodes)/(1-nodes)
    dr=2*weights/(1-nodes)**2
    for power in [.5,.75,1.,2.,4.]:
        amp=4*power*(power+1)*rad**2/(1+rad**2)**(power+2)
        deriv=amp*(2/rad-2*(power+2)*rad/(1+rad**2))
        sixth=8*pi/35*sum(dr*rad**2*amp**6)
        grad=4*pi/3*sum(dr*(rad**2*deriv**2+6*amp**2))
        ratio=sixth**(1/6)/np.sqrt(grad)
        print('curl',count,power,ratio,ratio/bound)
        assert ratio<bound
for count in [144,160]:
    rng=np.random.default_rng(96417)
    results=[]
    for trial in range(8):
        waves=rng.normal(size=(6,3))
        waves*=rng.uniform(5,8,(6,1))/np.linalg.norm(waves,axis=1)[:,None]
        vectors=rng.normal(size=(6,3))
        phase=rng.uniform(0,2*pi,6)
        def integrate(exponent):
            nodes,weights=np.polynomial.hermite.hermgauss(count)
            keep=abs(nodes)<9
            grid=nodes[keep]/np.sqrt(exponent)
            weights=weights[keep]
            total=0.
            for start in range(0,len(grid),8):
                coords=np.stack(np.meshgrid(grid[start:start+8],grid,grid,indexing='ij'),-1).reshape(-1,3)
                measure=np.einsum('i,j,k->ijk',weights[start:start+8],weights,weights).ravel()
                value=np.zeros((len(coords),3,3) if exponent==3 else (len(coords),3))
                for wave,vector,shift in zip(waves,vectors,phase):
                    loggrad=1j*wave-coords
                    curl=np.cross(loggrad,vector)
                    osc=np.exp(1j*(coords@wave+shift))[:,None]
                    if exponent==3:
                        jac=curl[:,:,None]*loggrad[:,None,:]
                        value+=(osc[:,:,None]*(jac+jac.transpose(0,2,1))/2).real
                    else:
                        value+=(osc*curl*((loggrad**2).sum(1)[:,None]-5)).real
                if exponent==3:
                    assert abs(value.trace(axis1=1,axis2=2)).max()<1e-10
                    total+=measure@(np.sum(value**2,axis=(1,2))**3)
                else:
                    total+=measure@np.sum(value**2,axis=1)/2
            return total/exponent**1.5
        results.append(float(integrate(3)**(1/6)/np.sqrt(integrate(1))))
    print('waves',count,results, max(results)/bound)
    assert max(results)<bound
