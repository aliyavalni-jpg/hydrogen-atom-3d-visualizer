import numpy as np
import streamlit as st
import plotly.graph_objects as go
from scipy.special import sph_harm_y, eval_genlaguerre, factorial

# Hydrogen atom, non-relativistic, spinless, Coulomb potential.
# Lengths are expressed in Bohr radii (a0); energies in eV.

st.set_page_config(page_title="Hydrogen Atom 3D Visualizer", page_icon="⚛️", layout="wide")

A0_ANGSTROM = 0.529177210903
RYDBERG_EV = 13.605693122994

def radial_wavefunction(n: int, l: int, r: np.ndarray) -> np.ndarray:
    """Normalized hydrogen radial function R_nl(r), with a0 = 1."""
    rho = 2.0 * r / n
    prefactor = (2.0 / n) ** 1.5 * np.sqrt(
        factorial(n - l - 1) / (2.0 * n * factorial(n + l))
    )
    return prefactor * np.exp(-rho / 2.0) * rho**l * eval_genlaguerre(n-l-1, 2*l+1, rho)

def hydrogen_density(n: int, l: int, m: int, x, y, z):
    r = np.sqrt(x*x + y*y + z*z)
    theta = np.arccos(np.divide(z, r, out=np.ones_like(r), where=r > 1e-12))
    phi = np.mod(np.arctan2(y, x), 2*np.pi)
    radial = radial_wavefunction(n, l, r)
    angular = sph_harm_y(l, m, theta, phi)
    return np.abs(radial * angular)**2

def make_orbital_figure(n: int, l: int, m: int, extent: float, resolution: int):
    axis = np.linspace(-extent, extent, resolution)
    x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
    density = hydrogen_density(n, l, m, x, y, z)
    # Hide very small values so the 3D plot focuses on the high-probability region.
    threshold = density.max() * 0.035
    fig = go.Figure(data=go.Isosurface(
        x=x.ravel(), y=y.ravel(), z=z.ravel(), value=density.ravel(),
        isomin=threshold, isomax=density.max()*0.82,
        surface_count=4, opacity=0.48, colorscale="Turbo",
        caps=dict(x_show=False, y_show=False, z_show=False),
        colorbar=dict(title="|ψ|² (a₀⁻³)")
    ))
    fig.update_layout(
        title=f"Distribusi probabilitas orbital ({n}{'spdf'[l]}, m={m})",
        scene=dict(
            xaxis_title="x (a₀)", yaxis_title="y (a₀)", zaxis_title="z (a₀)",
            aspectmode="cube"
        ),
        margin=dict(l=0, r=0, t=48, b=0), height=590
    )
    return fig

def make_radial_figure(n: int, l: int, extent: float):
    r = np.linspace(0, extent*1.8, 700)
    R = radial_wavefunction(n, l, r)
    P = r**2 * np.abs(R)**2
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=r, y=P, mode="lines", name="P(r) = r²|Rₙₗ(r)|²"))
    fig.update_layout(
        title="Distribusi probabilitas radial",
        xaxis_title="r (a₀)", yaxis_title="P(r) (a₀⁻¹)",
        margin=dict(l=10, r=10, t=48, b=10), height=360
    )
    return fig

st.title("⚛️ Hydrogen Atom 3D Visualizer")
st.caption("Visualisasi fungsi gelombang dan distribusi probabilitas elektron pada atom hidrogen tanpa spin.")

with st.sidebar:
    st.header("Parameter kuantum")
    n = st.selectbox("Bilangan kuantum utama, n", [1, 2, 3, 4], index=0)
    l = st.selectbox("Bilangan kuantum azimut, l", list(range(n)), index=0)
    m = st.selectbox("Bilangan kuantum magnetik, m", list(range(-l, l+1)), index=l)
    st.divider()
    st.header("Pengaturan visualisasi")
    extent = st.slider("Batas ruang (a₀)", 4.0, 24.0, float(max(8, 4*n)), 1.0)
    resolution = st.select_slider("Resolusi grid", options=[25, 31, 37, 43, 49], value=31)
    st.caption("Resolusi lebih tinggi menghasilkan permukaan lebih halus, tetapi perhitungan lebih berat.")

energy = -RYDBERG_EV / n**2
col1, col2, col3 = st.columns(3)
col1.metric("Keadaan kuantum", f"n={n}, l={l}, m={m}")
col2.metric("Energi elektron", f"{energy:.4f} eV")
col3.metric("Bentuk orbital", ["s", "p", "d", "f"][l] + f" (l={l})")

tab1, tab2, tab3 = st.tabs(["Orbital 3D", "Grafik radial", "Konsep fisika"])
with tab1:
    with st.spinner("Menghitung fungsi gelombang dan membangun visualisasi 3D..."):
        fig3d = make_orbital_figure(n, l, m, extent, resolution)
    st.plotly_chart(fig3d, use_container_width=True)
    st.info("Permukaan berwarna menunjukkan daerah dengan nilai |ψ(r,θ,φ)|² relatif besar. Ini adalah distribusi probabilitas, bukan lintasan elektron.")
with tab2:
    st.plotly_chart(make_radial_figure(n, l, extent), use_container_width=True)
    st.latex(r"P_{nl}(r)=r^2|R_{nl}(r)|^2")
    st.write("Grafik radial menunjukkan peluang menemukan elektron pada kulit bola berjari-jari r hingga r + dr, setelah faktor sudut diintegralkan.")
with tab3:
    st.subheader("Persamaan Schrödinger bebas waktu")
    st.latex(r"-\frac{\hbar^2}{2m_e}\nabla^2\psi+V(r)\psi=E\psi")
    st.latex(r"V(r)=-\frac{e^2}{4\pi\varepsilon_0r}")
    st.write("Untuk atom hidrogen, potensial Coulomb hanya bergantung pada jarak r dari inti. Dalam koordinat bola, pemisahan variabel menghasilkan bagian radial dan angular.")
    st.latex(r"\psi_{nlm}(r,\theta,\phi)=R_{nl}(r)Y_l^m(\theta,\phi)")
    st.markdown("""
    **Makna bilangan kuantum**
    - **n**: menentukan tingkat energi dan ukuran karakteristik orbital.
    - **l**: menentukan momentum sudut orbital dan jenis bentuk orbital (s, p, d, f).
    - **m**: menentukan komponen momentum sudut pada sumbu z dan orientasi/angular pattern.

    **Batas model:** aplikasi ini menggunakan model atom hidrogen non-relativistik, tanpa spin, tanpa struktur halus, dan tanpa koreksi medan eksternal.
    """)

st.divider()
st.caption("Catatan: energi hanya bergantung pada n untuk model Coulomb ideal ini. Visualisasi memakai harmonik bola kompleks; untuk m ≠ 0, bentuk yang ditampilkan adalah rapat probabilitas |ψ|².")
