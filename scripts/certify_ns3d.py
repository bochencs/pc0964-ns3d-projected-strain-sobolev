import numpy as np
import mpmath as mp

iv = mp.iv
iv.dps = 75
pi = iv.pi
old = 3456*pi**4
new = 11664*pi**4
sob = (2/(27*pi**4))**(iv.mpf(1)/6)
constant = (2/(19683*pi**4))**(iv.mpf(1)/4)
assert 1 in 27*pi**4*sob**6/2
assert 1 in 27*constant**4*new/32
for name, value in [('strain_L6', sob), ('C_NS_upper', constant),
                    ('Miller_C_equivalent', (32/(27*old))**(iv.mpf(1)/4)),
                    ('Eprime_coeff', 1/new), ('old_product', 2*iv.sqrt(2*old)),
                    ('product', 2*iv.sqrt(2*new)), ('ratio', iv.sqrt(new/old)),
                    ('gradient_blowup', (2*new)**(iv.mpf(1)/4))]:
    assert value.delta < iv.mpf('1e-60')
    print(name, value)

print('Floating diagnostics only; 2pi torus; normalized integrated quantities')
axes = (0, 1, 2)
size = 24
freq = np.fft.fftfreq(size, 1/size)
wave = np.stack(np.meshgrid(freq, freq, freq, indexing='ij'), -1)
square = (wave**2).sum(-1)
mask = ((square > 0) & (square <= 49))[..., None]
volume = (2*np.pi)**3
rng = np.random.default_rng(964)


def project(field):
    return mask*(field-wave*(field*wave).sum(-1, keepdims=True)/np.maximum(square[..., None], 1))


def physical(field):
    return np.fft.ifftn(field, axes=axes).real


def transform(field):
    return np.fft.fftn(field, axes=axes)


def evaluate(field):
    grad = physical(1j*field[..., :, None]*wave[..., None, :])
    strain = (grad + grad.swapaxes(-1, -2))/2
    lap = physical(-square[..., None]*field)
    adv = np.einsum('...ij,...j->...i', grad, physical(field))
    factor = volume/size**3
    direct = factor*(lap*adv).sum()
    prod = strain @ strain
    betchov = -4/3*factor*(prod*strain).sum()
    norm = (factor**2*(grad**2).sum()*(lap**2).sum())**0.75
    assert abs(direct-betchov) < 1e-12*norm
    assert np.abs(grad.trace(axis1=-1, axis2=-2)).max() < 1e-11
    ascent = project(1j*(transform(prod)*wave[..., None, :]).sum(-1))
    return direct/norm, ascent, abs(direct-betchov)/norm


angle = wave*2*np.pi/size
xx, yy, zz = np.moveaxis(angle, -1, 0)
tg = np.stack([np.sin(xx)*np.cos(yy)*np.cos(zz), -np.cos(xx)*np.sin(yy)*np.cos(zz), 0*xx], -1)
abc = np.sin(angle[..., [2, 0, 1]]) + np.cos(angle[..., [1, 2, 0]])
for label, data in [('TG', tg), ('ABC', abc)]:
    print(label, evaluate(transform(data))[0])
best = 0
for trial in range(4):
    velocity = project(transform(rng.normal(size=wave.shape)))
    for step in range(41):
        ratio, direction, residual = evaluate(velocity)
        best = max(best, abs(ratio))
        if step in (0, 40):
            print(trial, step, 'ratio', ratio, 'identity residual', residual)
        direction /= np.maximum(square*(square+9), 1)[..., None]
        velocity = 0.5*velocity/np.sqrt(np.mean(physical(velocity)**2)) + 0.5*direction/np.sqrt(np.mean(physical(direction)**2))
print('best periodic', best, 'fraction of R3 bound', best/float(constant.mid))
print('formal optimized cubic coefficient for that ratio', 27*best**4/32)

nodes, weights = np.polynomial.hermite.hermgauss(12)
grid = np.stack(np.meshgrid(nodes, nodes, nodes, indexing='ij'), -1)
weight = np.einsum('i,j,k->ijk', weights, weights, weights)
best = 0
for trial in range(128):
    matrix = rng.normal(size=(3, 3))
    curl = np.array([matrix[2, 1]-matrix[1, 2], matrix[0, 2]-matrix[2, 0], matrix[1, 0]-matrix[0, 1]])
    offset = rng.normal(size=3)
    axis, vector = rng.normal(size=(2, 3))
    axis /= np.linalg.norm(axis)
    for exponent in (1, 1.5):
        point = grid/np.sqrt(exponent)
        coord = (point @ axis)[..., None]
        linear = point @ matrix.T + offset + coord**2*vector
        cross = np.cross(axis, vector)
        poly = curl+2*coord*cross-np.cross(point, linear)
        jac = np.stack([2*axis[index]*cross-np.cross(unit, linear)-np.cross(point, matrix@unit+2*coord*axis[index]*vector) for index, unit in enumerate(np.eye(3))], -1)
        grad = jac-poly[..., :, None]*point[..., None, :]
        lap = -2*curl-2*np.cross(point, vector)-4*coord*cross-2*np.einsum('...ij,...j->...i', jac, point)+((point**2).sum(-1)-3)[..., None]*poly
        assert abs(grad.trace(axis1=-1, axis2=-2)).max() < 1e-11
        if exponent == 1:
            denom = ((weight[..., None, None]*grad**2).sum()*(weight[..., None]*lap**2).sum())**0.75
        else:
            direct = np.einsum('...ij,...j->...i', grad, poly)
            ratio = (weight[..., None]*direct*lap).sum()/exponent**1.5/denom
            best = max(best, abs(ratio))
print('best R3 curl Gaussian', best, 'fraction', best/float(constant.mid))
assert 1e-5 < best < float(constant.mid)
