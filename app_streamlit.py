import time
import streamlit as st
import plotly.graph_objects as go
import pandas as pd
from sim_wrapper import simulate_rocket

st.set_page_config(page_title="3D Rocket Trajectory Simulation", layout="wide")
st.title("3D Rocket Trajectory Simulation (C Physics Engine + Python UI)")
#3D Προσομοίωση Τροχιάς Πυραύλου

# --- Πλαϊνή μπάρα παραμέτρων (Sidebar) ---
st.sidebar.header("Παράμετροι Προσομοίωσης")
method = st.sidebar.selectbox("Αριθμητική Μέθοδος", ["rk4", "euler"], format_func=lambda m: "Runge-Kutta 4 (RK4)" if m == "rk4" else "Euler")
h = st.sidebar.select_slider("Χρονικό Βήμα h (s)", options=[0.2, 0.1, 0.05], value=0.05)

st.sidebar.subheader("Κατεύθυνση & Αεροδυναμική")
theta_deg = st.sidebar.slider("Γωνία ανύψωσης θ (°)", 10.0, 90.0, 80.0, 1.0)
phi_deg = st.sidebar.slider("Γωνία κατεύθυνσης φ (°)", -180.0, 180.0, 0.0, 5.0)
Cd = st.sidebar.slider("Συντελεστής αντίστασης Cd", 0.0, 1.0, 0.5, 0.05)

st.sidebar.subheader("Διάνυσμα Ανέμου w (m/s)")
wx = st.sidebar.number_input("wx (m/s)", value=0.0, step=1.0)
wy = st.sidebar.number_input("wy (m/s)", value=12.0, step=1.0)
wz = st.sidebar.number_input("wz (m/s)", value=0.0, step=1.0)

# --- Εκτέλεση κύριας προσομοίωσης μέσω C DLL + Χρονομέτρηση ---
t_start = time.perf_counter()
res = simulate_rocket(
    theta_deg=theta_deg,
    phi_deg=phi_deg,
    Cd=Cd,
    wind=(wx, wy, wz),
    h=h,
    method=method,
)
elapsed_ms = (time.perf_counter() - t_start) * 1000.0

# --- Κάρτες Βασικών Μετρικών (Βήμα 4) ---
c1, c2, c3, c4, c5 = st.columns(5)
c1.metric("Μέγιστο Ύψος (z_max)", f"{res['max_z']:.2f} m", f"στις t = {res['t_max_z']:.2f} s")
c2.metric("Διάρκεια Πτήσης (t_f)", f"{res['t_flight']:.2f} s")
c3.metric("Σημείο Προσγείωσης x_f", f"{res['x_final']:.2f} m")
c4.metric("Πλευρική Απόκλιση y_f", f"{res['y_final']:.2f} m")
c5.metric("Χρόνος C Solver", f"{elapsed_ms:.3f} ms", f"{res['num_steps']} βήματα")

# --- Καρτέλες Οπτικοποίησης & Πειραμάτων ---
tab1, tab2, tab3 = st.tabs(["3D Τροχιά & Ταχύτητα", "3D Animation Πτήσης", "Πειραματική Αξιολόγηση (Βήμα 5)"])

with tab1:
    col_3d, col_v = st.columns([1.3, 1])

    with col_3d:
        idx_max = int(res["z"].argmax())
        fig_3d = go.Figure()
        fig_3d.add_trace(go.Scatter3d(
            x=res["x"], y=res["y"], z=res["z"],
            mode="lines", name="Τροχιά", line=dict(color="#1f77b4", width=5)
        ))
        fig_3d.add_trace(go.Scatter3d(
            x=[0], y=[0], z=[0],
            mode="markers", name="Εκτόξευση (t=0)", marker=dict(size=6, color="green")
        ))
        fig_3d.add_trace(go.Scatter3d(
            x=[res["x"][idx_max]], y=[res["y"][idx_max]], z=[res["max_z"]],
            mode="markers", name="Μέγιστο Ύψος", marker=dict(size=7, color="orange")
        ))
        fig_3d.add_trace(go.Scatter3d(
            x=[res["x_final"]], y=[res["y_final"]], z=[0],
            mode="markers", name="Προσγείωση (z=0)", marker=dict(size=6, color="red")
        ))
        fig_3d.update_layout(
            title="Τρισδιάστατη Τροχιά Πυραύλου",
            scene=dict(xaxis_title="x (m)", yaxis_title="y (m)", zaxis_title="z (m)"),
            height=520, margin=dict(l=0, r=0, b=0, t=40)
        )
        st.plotly_chart(fig_3d, width="stretch")

    with col_v:
        fig_v = go.Figure()
        fig_v.add_trace(go.Scatter(
            x=res["t"], y=res["speed"],
            mode="lines", name="|v(t)|", line=dict(color="#2ca02c", width=3)
        ))
        fig_v.add_vline(x=8.0, line_dash="dash", line_color="red", annotation_text="tb = 8s (Burnout)")
        fig_v.update_layout(
            title="Μέτρο Ταχύτητας v(t) συναρτήσει του χρόνου",
            xaxis_title="Χρόνος t (s)", yaxis_title="Ταχύτητα v (m/s)",
            height=520, margin=dict(l=0, r=0, b=0, t=40)
        )
        st.plotly_chart(fig_v, width="stretch")

with tab2:
    # Υποδειγματοληψία για ομαλό animation (~60 καρέ)
    step_anim = max(1, len(res["t"]) // 60)
    frames = [
        go.Frame(
            data=[
                go.Scatter3d(x=res["x"][:k+1], y=res["y"][:k+1], z=res["z"][:k+1], mode="lines", line=dict(color="#1f77b4", width=4)),
                go.Scatter3d(x=[res["x"][k]], y=[res["y"][k]], z=[res["z"][k]], mode="markers", marker=dict(size=7, color="red")),
            ],
            name=f"{res['t'][k]:.1f}s"
        )
        for k in range(0, len(res["t"]), step_anim)
    ]
    fig_anim = go.Figure(
        data=[
            go.Scatter3d(x=[0], y=[0], z=[0], mode="lines", name="Διαδρομή"),
            go.Scatter3d(x=[0], y=[0], z=[0], mode="markers", name="Πύραυλος", marker=dict(size=7, color="red")),
        ],
        layout=go.Layout(
            title="3D Κινούμενη Απεικόνιση Πτήσης",
            scene=dict(
                xaxis=dict(range=[min(0, res["x"].min()), res["x"].max() * 1.05], title="x (m)"),
                yaxis=dict(range=[min(0, res["y"].min()), max(10, res["y"].max() * 1.1)], title="y (m)"),
                zaxis=dict(range=[0, res["max_z"] * 1.1], title="z (m)"),
            ),
            height=560,
            updatemenus=[
                dict(
                    type="buttons",
                    bgcolor="#e2e8f0",
                    bordercolor="#1e293b",
                    borderwidth=1.5,
                    font=dict(
                        color="#000000",
                        size=14,
                        weight="bold",
                    ),
                    buttons=[
                        dict(
                            label="▶ Play",
                            method="animate",
                            args=[None, {"frame": {"duration": 40, "redraw": True}}],
                        )
                    ],
                )
            ],
        ),
        frames=frames
    )
    st.plotly_chart(fig_anim, width="stretch")

with tab3:
    st.subheader("1. Σύγκριση Euler vs RK4 για h ∈ {0.2, 0.1, 0.05} (Άνεμος w = [0, 12, 0])")
    rows_h = []
    for m_name in ["euler", "rk4"]:
        for h_val in [0.2, 0.1, 0.05]:
            r = simulate_rocket(theta_deg=theta_deg, phi_deg=phi_deg, Cd=Cd, wind=(wx, wy, wz), h=h_val, method=m_name)
            rows_h.append({
                "Μέθοδος": m_name.upper(), "h (s)": h_val,
                "z_max (m)": round(r["max_z"], 4), "t_max (s)": round(r["t_max_z"], 4),
                "t_flight (s)": round(r["t_flight"], 4), "x_f (m)": round(r["x_final"], 4), "y_f (m)": round(r["y_final"], 4)
            })
    st.dataframe(pd.DataFrame(rows_h), width="stretch", hide_index=True)

    st.subheader("2. Οι 4 Περιπτώσεις Ανέμου & Αντίστασης (RK4, h = 0.05 s)")
    cases = [
        ("1. Χωρίς άνεμο w=[0,0,0]", (0.0, 0.0, 0.0), 0.5),
        ("2. Πλευρικός άνεμος w=[0,12,0]", (0.0, 12.0, 0.0), 0.5),
        ("3. Ισχυρός άνεμος w=[0,20,0]", (0.0, 20.0, 0.0), 0.5),
        ("4. Χωρίς αντίσταση (Cd=0)", (0.0, 12.0, 0.0), 0.0),
    ]
    rows_cases = []
    fig_cases = go.Figure()
    for label, w_vec, cd_val in cases:
        r = simulate_rocket(theta_deg=theta_deg, phi_deg=phi_deg, Cd=cd_val, wind=w_vec, h=0.05, method="rk4")
        rows_cases.append({
            "Περίπτωση": label, "z_max (m)": round(r["max_z"], 2),
            "t_flight (s)": round(r["t_flight"], 2), "x_f (m)": round(r["x_final"], 2), "y_f (m)": round(r["y_final"], 2)
        })
        fig_cases.add_trace(go.Scatter3d(x=r["x"], y=r["y"], z=r["z"], mode="lines", name=label, line=dict(width=4)))

    st.dataframe(pd.DataFrame(rows_cases), width="stretch", hide_index=True)
    fig_cases.update_layout(title="Σύγκριση Τροχιών των 4 Πειραματικών Περιπτώσεων", scene=dict(xaxis_title="x (m)", yaxis_title="y (m)", zaxis_title="z (m)"), height=500)
    st.plotly_chart(fig_cases, width="stretch")