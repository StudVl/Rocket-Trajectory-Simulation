import ctypes
import os
import numpy as np


# 1. Αντιστοίχιση των C structs σε Python ctypes.Structure
class SimParams(ctypes.Structure):
    _fields_ = [
        ("m0", ctypes.c_double),
        ("T0", ctypes.c_double),
        ("beta", ctypes.c_double),
        ("tb", ctypes.c_double),
        ("theta_deg", ctypes.c_double),
        ("phi_deg", ctypes.c_double),
        ("g", ctypes.c_double),
        ("rho", ctypes.c_double),
        ("Cd", ctypes.c_double),
        ("A", ctypes.c_double),
        ("wx", ctypes.c_double),
        ("wy", ctypes.c_double),
        ("wz", ctypes.c_double),
        ("h", ctypes.c_double),
        ("method", ctypes.c_int),
    ]


class FlightMetrics(ctypes.Structure):
    _fields_ = [
        ("num_steps", ctypes.c_int),
        ("max_z", ctypes.c_double),
        ("t_max_z", ctypes.c_double),
        ("t_flight", ctypes.c_double),
        ("x_final", ctypes.c_double),
        ("y_final", ctypes.c_double),
    ]


# 2. Φόρτωση του rocket_sim.dll από τον ίδιο φάκελο
_dll_name = "rocket_sim.dll" if os.name == "nt" else "rocket_sim.so"
_dll_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), _dll_name)
_lib = ctypes.CDLL(_dll_path)

# Τύπος δείκτη για 1D συνεχόμενους πίνακες double της NumPy
_DOUBLE_ARRAY_1D = np.ctypeslib.ndpointer(
    dtype=np.float64, ndim=1, flags="C_CONTIGUOUS"
)

# Δήλωση τύπων ορισμάτων (argtypes) και επιστροφής (restype)
_lib.run_simulation.argtypes = [
    SimParams,
    ctypes.c_int,
    _DOUBLE_ARRAY_1D,  # t_out
    _DOUBLE_ARRAY_1D,  # x_out
    _DOUBLE_ARRAY_1D,  # y_out
    _DOUBLE_ARRAY_1D,  # z_out
    _DOUBLE_ARRAY_1D,  # vx_out
    _DOUBLE_ARRAY_1D,  # vy_out
    _DOUBLE_ARRAY_1D,  # vz_out
]
_lib.run_simulation.restype = FlightMetrics


def simulate_rocket(
    m0=50.0,
    T0=1200.0,
    beta=1.0,
    tb=8.0,
    theta_deg=80.0,
    phi_deg=0.0,
    g=9.81,
    rho=1.225,
    Cd=0.5,
    A=0.03,
    wind=(0.0, 12.0, 0.0),
    h=0.05,
    method="rk4",
    max_len=100000,
):
    method_code = 0 if method.lower() == "euler" else 1

    params = SimParams(
        m0=m0,
        T0=T0,
        beta=beta,
        tb=tb,
        theta_deg=theta_deg,
        phi_deg=phi_deg,
        g=g,
        rho=rho,
        Cd=Cd,
        A=A,
        wx=wind[0],
        wy=wind[1],
        wz=wind[2],
        h=h,
        method=method_code,
    )

    # Δέσμευση πινάκων NumPy (ισοδύναμο με double arr[100000] = {0} στη C)
    t_arr = np.zeros(max_len, dtype=np.float64)
    x_arr = np.zeros(max_len, dtype=np.float64)
    y_arr = np.zeros(max_len, dtype=np.float64)
    z_arr = np.zeros(max_len, dtype=np.float64)
    vx_arr = np.zeros(max_len, dtype=np.float64)
    vy_arr = np.zeros(max_len, dtype=np.float64)
    vz_arr = np.zeros(max_len, dtype=np.float64)

    # Κλήση της compiled C συνάρτησης
    metrics = _lib.run_simulation(
        params,
        max_len,
        t_arr,
        x_arr,
        y_arr,
        z_arr,
        vx_arr,
        vy_arr,
        vz_arr,
    )

    n = metrics.num_steps
    vx = vx_arr[:n]
    vy = vy_arr[:n]
    vz = vz_arr[:n]
    speed = np.sqrt(vx**2 + vy**2 + vz**2)

    return {
        "t": t_arr[:n],
        "x": x_arr[:n],
        "y": y_arr[:n],
        "z": z_arr[:n],
        "vx": vx,
        "vy": vy,
        "vz": vz,
        "speed": speed,
        "max_z": metrics.max_z,
        "t_max_z": metrics.t_max_z,
        "t_flight": metrics.t_flight,
        "x_final": metrics.x_final,
        "y_final": metrics.y_final,
        "num_steps": n,
    }


if __name__ == "__main__":
    print(f"{'Method':<8} {'h (s)':<8} {'Max Z (m)':<12} {'t_max (s)':<12} {'t_flight (s)':<14} {'x_f (m)':<12} {'y_f (m)':<12}")
    print("-" * 82)
    for method in ["euler", "rk4"]:
        for h in [0.2, 0.1, 0.05]:
            res = simulate_rocket(theta_deg=80.0, wind=(0.0, 12.0, 0.0), h=h, method=method)
            print(
                f"{method.upper():<8} {h:<8.2f} {res['max_z']:<12.4f} {res['t_max_z']:<12.4f} "
                f"{res['t_flight']:<14.4f} {res['x_final']:<12.4f} {res['y_final']:<12.4f}"
            )