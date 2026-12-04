"""Pruebas independientes: no ejecuta MATLAB ni requiere CAD privado."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.io import loadmat


def referencia_fresnel():
    """Malla sintetica: comparar convolucion FFT con suma directa de Fresnel."""
    n, dx, lam, z = 64, 0.020/2048, 532e-9, 0.6
    x = (np.arange(n)-n//2)*dx
    idx = np.arange(24, 41)
    m = 128
    d = np.arange(idx[0]-(n-1), idx[-1]+1)
    k = 2*np.pi/lam
    c = dx**2/(1j*lam*z)
    kernel = np.zeros(m, complex)
    kernel[d % m] = np.exp(1j*k*(d*dx)**2/(2*z))
    f = np.fft.fft(kernel)
    transfer = c*np.outer(f, f)
    rng = np.random.default_rng(7)
    u = np.exp(2j*np.pi*rng.random((n, n)))
    b = np.exp(2j*np.pi*rng.random((len(idx), len(idx))))
    p = np.zeros((m,m), complex); p[:n,:n] = u
    fft = np.fft.ifft2(np.fft.fft2(p)*transfer)[np.ix_(idx,idx)]
    g = np.exp(1j*k*(x[idx,None]-x[None,:])**2/(2*z))
    direct = c*g@u@g.T
    p[:] = 0; p[np.ix_(idx,idx)] = b
    adj = np.fft.ifft2(np.fft.fft2(p)*transfer.conj())[:n,:n]
    lhs, rhs = np.vdot(fft,b), np.vdot(u,adj)
    e = float(np.linalg.norm(fft-direct)/np.linalg.norm(direct))
    ea = float(abs(lhs-rhs)/max(abs(lhs),abs(rhs),np.finfo(float).eps))
    assert e < 1e-10 and ea < 1e-10
    return {'error_relativo_FFT_vs_suma_directa': e, 'error_adjunto': ea,
            'malla_sintetica': n, 'lambda_nm': lam*1e9, 'distancia_m': z}


def revisar_mat(path):
    """Recalcula similitud y maximo axial; no infiere potencia de imagen normalizada."""
    s = loadmat(path, squeeze_me=True)
    required = {'Ie','Te','depths','axial','score1','bestDepth','capture'}
    missing = required-s.keys()
    if missing:
        raise ValueError(f'MAT incompatible; faltan: {sorted(missing)}')
    t = np.sqrt(np.maximum(s['Te'],0)); a = np.sqrt(np.maximum(s['Ie'],0))
    if a.shape != t.shape or not np.linalg.norm(a)*np.linalg.norm(t):
        raise ValueError('Imagenes incompatibles o vacias')
    score = float(np.sum(a*t)/(np.linalg.norm(a)*np.linalg.norm(t)))
    depths = np.asarray(s['depths']).ravel(); axial = np.asarray(s['axial']).ravel()
    j = int(np.argmax(axial)); peak = float(depths[j]); v = float(axial[j])
    assert abs(score-float(s['score1']))<1e-8, 'Similitud inconsistente'
    assert abs(peak-float(s['bestDepth']))<1e-8, 'Pico axial inconsistente'
    assert abs(score-float(axial[np.argmin(abs(depths-2))]))<1e-8, 'Similitud a 2 m inconsistente'
    assert 0<=float(s['capture'])<=1, 'Captura fuera de rango'
    mask = axial>=0.95*v
    result = {'archivo':Path(path).name, 'similitud_recalculada':score,
              'pico_axial_m':peak, 'captura_reportada_pct':100*float(s['capture']),
              'planos_con_similitud_mayor_igual_95pct_del_pico_m':depths[mask].tolist(),
              'similitud_1_9m':float(axial[np.argmin(abs(depths-1.9))]),
              'similitud_2_1m':float(axial[np.argmin(abs(depths-2.1))]),
              'paso_axial_m':float(np.median(np.diff(depths)))}
    if 'capture0' in s: result['captura_convencional_reportada_pct']=100*float(s['capture0'])
    if 'score0' in s: result['similitud_convencional_reportada']=float(s['score0'])
    return result


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mat',nargs='?',help='MAT de R1, R3 o RFinal.1 (opcional)')
    args=p.parse_args()
    result={'referencia_sintetica':referencia_fresnel()}
    if args.mat: result['revision_mat']=revisar_mat(args.mat)
    print(json.dumps(result,indent=2,ensure_ascii=False))
