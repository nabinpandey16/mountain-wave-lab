"""Parameter sweep of hydrostatic error and layered propagation."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import vertical_m,uniform,layered,stability

def main():
    out=Path(__file__).resolve().parent/"results"; out.mkdir(exist_ok=True)
    z=np.linspace(0,12000,481)
    U,N,h=15.,.012,50.
    wavelengths=np.geomspace(4e3,80e3,80)
    rows=[]
    for L in wavelengths:
        k=2*np.pi/L
        full=uniform(z,k,N,U,h); hy=uniform(z,k,N,U,h,True)
        err=np.linalg.norm(hy-full)/np.linalg.norm(full)
        rows.append([L,U,N,vertical_m(k,N,U).real,vertical_m(k,N,U).imag,err,abs(full[-1]/full[0])])
    with (out/"uniform_sweep.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["wavelength_m","U_m_s","N_s_inverse","m_real_m_inverse","m_imag_m_inverse","relative_l2_hydro_error","top_surface_amplitude_ratio"]);w.writerows(rows)
    fig,ax=plt.subplots(1,3,figsize=(13,3.8),layout="constrained")
    array=np.array(rows)
    ax[0].semilogx(array[:,0]/1000,array[:,5],color="#2459a5")
    ax[0].axvline(2*np.pi*U/N/1000,ls="--",color="black",label="Propagation cutoff")
    ax[0].legend(fontsize=8)
    ax[0].set(xlabel="Horizontal wavelength (km)",ylabel="Relative L2 error",title="Hydrostatic approximation")
    ax[1].plot(stability(z),z/1000,color="#387d60")
    ax[1].set(xlabel="N (s⁻¹)",ylabel="Altitude (km)",title="Idealized stability profile")
    outputs=[]
    for L in [6000.,9000.,15000.,30000.]:
        k=2*np.pi/L
        w,d=layered(z,k,stability,U,h)
        # Wronskian flux proxy Im(conj(w)*w_z) must be constant for real m².
        flux=np.imag(np.conj(w)*d)
        residual=np.max(np.abs(flux-flux[0]))/max(np.max(np.abs(w)*np.abs(d)),1e-20)
        ratio=abs(w/w[0])
        ax[2].plot(ratio,z/1000,label=f"{L/1000:g} km")
        outputs.extend([[L,zi,wi.real,wi.imag,ri,fi,residual] for zi,wi,ri,fi in zip(z,w,ratio,flux)])
        print("Wavelength km, top/surface amplitude, normalized flux drift:",L/1000,ratio[-1],residual)
    ax[2].set(xlabel="Amplitude / surface amplitude",ylabel="Altitude (km)",title="Layered wave response")
    ax[2].legend(fontsize=8)
    for a in ax: a.spines[["top","right"]].set_visible(False); a.grid(alpha=.15)
    fig.savefig(out/"mountain_wave_benchmark.svg"); plt.close(fig)
    with (out/"layered_profiles.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["wavelength_m","height_m","vertical_velocity_real_m_s","vertical_velocity_imag_m_s","amplitude_ratio","wronskian_proxy","normalized_flux_drift"]);w.writerows(outputs)
    print("Uniform propagation cutoff km:",2*np.pi*U/N/1000)

if __name__=="__main__": main()
