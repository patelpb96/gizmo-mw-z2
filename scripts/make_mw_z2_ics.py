"""
Initial conditions for a low-resolution, gas-rich Milky Way progenitor at z ~ 2,
written in GIZMO HDF5 format.

Units (GIZMO code units): length = kpc, mass = 1e10 Msun, velocity = km/s
  -> time unit = 0.9778 Gyr, G = 43009.1

Components
  PartType1: dark-matter halo, Hernquist profile matched to an NFW halo at z=2
  PartType2: exponential stellar disk (sech^2 vertical)
  PartType3: stellar bulge (Hernquist)
  PartType0: gas = exponential gas disk (f_gas ~ 55% of disk baryons, typical at z~2)
               + hot rotating CGM (beta-model) in hydrostatic equilibrium

Velocities
  spherical components : isotropic Jeans equation in the (spherically averaged) total potential
  stellar disk          : sigma_z from isothermal sheet, sigma_R from sigma_z, asymmetric drift, epicyclic sigma_phi
  gas disk              : circular velocity corrected for the radial pressure gradient
  CGM                   : hydrostatic temperature profile, slow rotation
"""
import argparse
import numpy as np
import h5py
from scipy.special import i0, i1, k0, k1
from scipy.integrate import cumulative_trapezoid

G = 43009.1               # kpc (km/s)^2 / (1e10 Msun)
KPC_KMS_GYR = 0.9778      # code time unit in Gyr
MP = 1.6726e-24
KB = 1.3807e-16
GAMMA = 5.0 / 3.0


def u_from_T(T, mu):
    """specific internal energy in (km/s)^2 for temperature T [K] and mean molecular weight mu"""
    return KB * T / ((GAMMA - 1.0) * mu * MP) / 1e10


def hubble_z(z, h=0.7, om=0.3, ol=0.7):
    """H(z) in km/s/kpc"""
    return 0.1 * h * np.sqrt(om * (1 + z) ** 3 + ol)


def sample_hernquist(n, M, a, rmax, rng):
    """positions for a Hernquist sphere truncated at rmax; returns (pos, mass_in_particles)"""
    fmax = (rmax / (rmax + a)) ** 2
    q = rng.uniform(0, fmax, n)
    sq = np.sqrt(q)
    r = a * sq / (1 - sq)
    return r, isotropic(r, rng), M * fmax


def isotropic(r, rng):
    n = len(r)
    cth = rng.uniform(-1, 1, n)
    phi = rng.uniform(0, 2 * np.pi, n)
    sth = np.sqrt(1 - cth ** 2)
    return np.column_stack([r * sth * np.cos(phi), r * sth * np.sin(phi), r * cth])


def exp_disk_vc2(R, M, Rd):
    """midplane circular velocity^2 of a razor-thin exponential disk (Freeman 1970)"""
    Sigma0 = M / (2 * np.pi * Rd ** 2)
    y = np.maximum(R, 1e-6) / (2 * Rd)
    return 4 * np.pi * G * Sigma0 * Rd * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="mw_z2_ics.hdf5")
    ap.add_argument("--mgas", type=float, default=1.33e-5, help="baryonic particle mass [1e10 Msun]")
    ap.add_argument("--mdm", type=float, default=1.0e-4, help="DM particle mass [1e10 Msun]")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    # ---------------- physical setup: MW progenitor at z = 2 ----------------
    z = 2.0
    M200 = 30.0                     # 3e11 Msun total halo mass at z=2 (MW main-progenitor, e.g. Behroozi+13 / Wechsler+02 MAH)
    c200 = 4.5                      # concentration at z=2 for this mass
    Hz = hubble_z(z)
    R200 = (G * M200 / (100 * Hz ** 2)) ** (1 / 3)
    rs = R200 / c200
    a_h = rs * np.sqrt(2 * (np.log(1 + c200) - c200 / (1 + c200)))   # Springel+05 NFW->Hernquist match
    M_dm = 28.0                     # Hernquist total DM mass
    rmax_dm = 10 * a_h

    M_bulge, a_b = 0.30, 0.35       # 3e9 Msun compact bulge
    M_star, Rd_s, z0_s = 1.00, 1.6, 0.30   # 1e10 Msun stellar disk, thick (z~2 disks are thick+turbulent)
    M_gdisk, Rd_g, z0_g = 1.60, 2.4, 0.15  # 1.6e10 Msun gas disk -> f_gas ~ 55% of disk baryons
    M_cgm, rc_cgm, rmax_cgm = 0.50, 10.0, R200   # 5e9 Msun hot CGM
    Z_disk = 0.3                    # metallicity [solar] (set in-code via InitMetallicity)

    print(f"z={z}: H(z)={Hz*1000:.1f} km/s/Mpc  R200={R200:.1f} kpc  rs={rs:.2f}  a_hern={a_h:.2f} kpc")

    # ---------------- sample positions ----------------
    n_dm = int(M_dm * (rmax_dm / (rmax_dm + a_h)) ** 2 / args.mdm)
    r_dm, pos_dm, Mdm_in = sample_hernquist(n_dm, M_dm, a_h, rmax_dm, rng)
    m_dm = Mdm_in / n_dm

    n_b = int(M_bulge / args.mgas)
    r_b, pos_b, Mb_in = sample_hernquist(n_b, M_bulge, a_b, 30 * a_b, rng)
    m_b = Mb_in / n_b

    def sample_exp_disk(n, Rd, z0, Rmax):
        R = rng.gamma(2.0, Rd, size=3 * n)
        R = R[R < Rmax][:n]
        phi = rng.uniform(0, 2 * np.pi, n)
        zz = z0 * np.arctanh(rng.uniform(-0.999, 0.999, n))
        return R, phi, zz

    n_s = int(M_star / args.mgas)
    R_s, phi_s, z_s = sample_exp_disk(n_s, Rd_s, z0_s, 8 * Rd_s)
    m_s = M_star / n_s

    n_g = int(M_gdisk / args.mgas)
    R_g, phi_g, z_g = sample_exp_disk(n_g, Rd_g, z0_g, 8 * Rd_g)
    m_g = M_gdisk / n_g

    # CGM: rho ~ 1/(1+(r/rc)^2) -> M(<r) ~ r - rc*atan(r/rc); invert numerically
    n_c = int(M_cgm / args.mgas)
    rgrid = np.linspace(0, rmax_cgm, 20001)
    Mc = rgrid - rc_cgm * np.arctan(rgrid / rc_cgm)
    Mc /= Mc[-1]
    r_c = np.interp(rng.uniform(0, 1, n_c), Mc, rgrid)
    pos_c = isotropic(r_c, rng)
    m_c = M_cgm / n_c

    # ---------------- total enclosed mass (spherical approx) ----------------
    rr = np.logspace(-3, np.log10(rmax_dm * 1.5), 4000)

    def Mexp(r, M, Rd):
        x = r / Rd
        return M * (1 - (1 + x) * np.exp(-x))

    M_hern = lambda r, M, a, rmax: M * np.minimum(r, rmax) ** 2 / (np.minimum(r, rmax) + a) ** 2
    Mcgm_r = M_cgm * np.interp(rr, rgrid, Mc, right=1.0)
    M_sph = M_hern(rr, M_dm, a_h, rmax_dm) + M_hern(rr, M_bulge, a_b, 30 * a_b) + Mcgm_r
    M_tot = M_sph + Mexp(rr, M_star, Rd_s) + Mexp(rr, M_gdisk, Rd_g)

    def jeans_sigma2(rho_fn):
        """isotropic Jeans: sigma_r^2(r) = 1/rho int_r^inf rho G M / r'^2 dr'"""
        rho = rho_fn(rr)
        integrand = rho * G * M_tot / rr ** 2
        cum = cumulative_trapezoid(integrand[::-1], -rr[::-1], initial=0)[::-1]  # int_r^rmax
        return cum / np.maximum(rho, 1e-300)

    rho_hern = lambda a: (lambda r: 1.0 / (r * (r + a) ** 3))
    s2_dm = jeans_sigma2(rho_hern(a_h))
    s2_b = jeans_sigma2(rho_hern(a_b))

    vesc = lambda r: np.sqrt(2 * G * np.interp(r, rr, M_tot) / r + 2 * G * M_dm / (rmax_dm + a_h))

    def iso_vel(r, s2tab):
        s = np.sqrt(np.interp(r, rr, s2tab))
        v = rng.normal(size=(len(r), 3)) * s[:, None]
        vmax = 0.95 * vesc(r)
        vm = np.linalg.norm(v, axis=1)
        bad = vm > vmax
        v[bad] *= (vmax[bad] / vm[bad])[:, None]
        return v

    vel_dm = iso_vel(r_dm, s2_dm)
    vel_b = iso_vel(r_b, s2_b)

    # ---------------- disk rotation curve (midplane) ----------------
    Rg = np.linspace(0.005, 40, 8000)
    vc2 = G * np.interp(Rg, rr, M_sph) / Rg + exp_disk_vc2(Rg, M_star, Rd_s) + exp_disk_vc2(Rg, M_gdisk, Rd_g)
    Om2 = vc2 / Rg ** 2
    kap2 = Rg * np.gradient(Om2, Rg) + 4 * Om2
    kap2 = np.maximum(kap2, 1e-6)

    # stellar disk kinematics
    Sig_s = M_star / (2 * np.pi * Rd_s ** 2) * np.exp(-R_s / Rd_s)
    Sig_g = M_gdisk / (2 * np.pi * Rd_g ** 2) * np.exp(-R_s / Rd_g)
    sz2 = np.pi * G * (Sig_s + Sig_g) * z0_s
    sR2 = 2.0 * sz2
    vc2_s = np.interp(R_s, Rg, vc2)
    k2_4O2 = np.interp(R_s, Rg, kap2 / (4 * Om2))
    sphi2 = sR2 * k2_4O2
    vphi_mean2 = vc2_s + sR2 * (1 - k2_4O2 - 2 * R_s / Rd_s)
    vphi_mean = np.sqrt(np.maximum(vphi_mean2, 0.1 * vc2_s))
    vR = rng.normal(size=n_s) * np.sqrt(sR2)
    vphi = vphi_mean + rng.normal(size=n_s) * np.sqrt(sphi2)
    vz = rng.normal(size=n_s) * np.sqrt(sz2)
    cp, sp = np.cos(phi_s), np.sin(phi_s)
    pos_s = np.column_stack([R_s * cp, R_s * sp, z_s])
    vel_s = np.column_stack([vR * cp - vphi * sp, vR * sp + vphi * cp, vz])

    # gas disk: T = 1e4 K, mu = 0.6 (ionized start; it will cool)
    T_gd = 1.0e4
    u_gd = u_from_T(T_gd, 0.6)
    cs2 = (GAMMA - 1) * u_gd
    vc2_g = np.interp(R_g, Rg, vc2)
    vphi_g = np.sqrt(np.maximum(vc2_g - cs2 * R_g / Rd_g, 0.0))
    cp, sp = np.cos(phi_g), np.sin(phi_g)
    pos_g = np.column_stack([R_g * cp, R_g * sp, z_g])
    vel_g = np.column_stack([-vphi_g * sp, vphi_g * cp, np.zeros(n_g)])
    u_g = np.full(n_g, u_gd)

    # CGM: hydrostatic P(r) = P_out + int_r^rmax rho G M / r^2 dr
    rho_c = lambda r: 1.0 / (1 + (r / rc_cgm) ** 2)
    rh = np.logspace(-2, np.log10(rmax_cgm), 3000)
    Mh = np.interp(rh, rr, M_tot)
    integ = rho_c(rh) * G * Mh / rh ** 2
    P = cumulative_trapezoid(integ[::-1], -rh[::-1], initial=0)[::-1]
    P += rho_c(rmax_cgm) * G * Mh[-1] / rmax_cgm / 3.0     # outer boundary ~ virial pressure
    u_tab = P / rho_c(rh) / (GAMMA - 1)
    u_c = np.interp(r_c, rh, u_tab)
    # slow rotation: v_phi = f_rot * v_c(r) in cylindrical direction (lambda-ish spin of hot halo)
    f_rot = 0.3
    vc_c = np.sqrt(G * np.interp(r_c, rr, M_tot) / r_c)
    Rcyl = np.hypot(pos_c[:, 0], pos_c[:, 1])
    vphi_c = f_rot * vc_c * Rcyl / np.maximum(r_c, 1e-6)
    phi_c = np.arctan2(pos_c[:, 1], pos_c[:, 0])
    vel_c = np.column_stack([-vphi_c * np.sin(phi_c), vphi_c * np.cos(phi_c), np.zeros(n_c)])
    T_c = u_c * 1e10 * (GAMMA - 1) * 0.6 * MP / KB

    # ---------------- assemble ----------------
    gas_pos = np.vstack([pos_g, pos_c]); gas_vel = np.vstack([vel_g, vel_c])
    gas_m = np.concatenate([np.full(n_g, m_g), np.full(n_c, m_c)])
    gas_u = np.concatenate([u_g, u_c])

    allp = [gas_pos, pos_dm, pos_s, pos_b]
    allv = [gas_vel, vel_dm, vel_s, vel_b]
    allm = [gas_m, np.full(n_dm, m_dm), np.full(n_s, m_s), np.full(n_b, m_b)]
    mt = np.concatenate(allm)
    com = (np.vstack(allp) * mt[:, None]).sum(0) / mt.sum()
    vcom = (np.vstack(allv) * mt[:, None]).sum(0) / mt.sum()
    allp = [p - com for p in allp]
    allv = [v - vcom for v in allv]

    npart = np.array([len(gas_m), n_dm, n_s, n_b, 0, 0], dtype=np.uint32)
    with h5py.File(args.out, "w") as f:
        h = f.create_group("Header")
        h.attrs["NumPart_ThisFile"] = npart
        h.attrs["NumPart_Total"] = npart
        h.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.uint32)
        h.attrs["MassTable"] = np.zeros(6)
        h.attrs["Time"] = 0.0
        h.attrs["Redshift"] = z
        h.attrs["BoxSize"] = 1000.0
        h.attrs["NumFilesPerSnapshot"] = 1
        h.attrs["Omega0"] = 0.0
        h.attrs["OmegaLambda"] = 0.0
        h.attrs["HubbleParam"] = 1.0
        h.attrs["Flag_Sfr"] = 1
        h.attrs["Flag_Cooling"] = 1
        h.attrs["Flag_StellarAge"] = 1
        h.attrs["Flag_Metals"] = 0
        h.attrs["Flag_Feedback"] = 1
        h.attrs["Flag_DoublePrecision"] = 0
        pid = 1
        for t, (p, v, m) in enumerate(zip(allp, allv, allm)):
            g = f.create_group(f"PartType{t}")
            g.create_dataset("Coordinates", data=p.astype(np.float32))
            g.create_dataset("Velocities", data=v.astype(np.float32))
            g.create_dataset("ParticleIDs", data=np.arange(pid, pid + len(m), dtype=np.uint32))
            g.create_dataset("Masses", data=m.astype(np.float32))
            if t == 0:
                g.create_dataset("InternalEnergy", data=gas_u.astype(np.float32))
            pid += len(m)

    vc_show = np.sqrt(np.interp([2, 5, 10, 20], Rg, vc2))
    print(f"N: gas={npart[0]} (disk {n_g}, CGM {n_c})  DM={n_dm}  disk*={n_s}  bulge={n_b}  total={npart.sum()}")
    print(f"particle masses [Msun]: gas {m_g*1e10:.3g}  DM {m_dm*1e10:.3g}  stars {m_s*1e10:.3g}")
    print(f"v_c(R=2,5,10,20 kpc) = {np.round(vc_show,1)} km/s")
    print(f"CGM T range: {T_c.min():.3g} - {T_c.max():.3g} K (median {np.median(T_c):.3g})")
    print(f"stellar disk sigma_z(R=Rd)={np.sqrt(np.interp(Rd_s, R_s[np.argsort(R_s)], sz2[np.argsort(R_s)])):.1f} km/s")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
