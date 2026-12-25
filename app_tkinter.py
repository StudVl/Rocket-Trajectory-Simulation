import time
import tkinter as tk
from tkinter import ttk
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from sim_wrapper import simulate_rocket


class RocketApp:
    def __init__(self, root):
        self.root = root
        self.root.title("3D Rocket Trajectory Simulation (C + Tkinter/Matplotlib)")
        self.root.geometry("1200x680")

        # Αριστερό πάνελ ελέγχου
        ctrl = ttk.Frame(root, padding=12)
        ctrl.pack(side=tk.LEFT, fill=tk.Y)

        ttk.Label(ctrl, text="Παράμετροι Πτήσης", font=("Segoe UI", 12, "bold")).pack(pady=(0, 10))

        self.method_var = tk.StringVar(value="rk4")
        ttk.Label(ctrl, text="Μέθοδος:").pack(anchor="w")
        ttk.Combobox(ctrl, textvariable=self.method_var, values=["rk4", "euler"], state="readonly").pack(fill=tk.X, pady=(0, 8))

        self.h_var = tk.DoubleVar(value=0.05)
        ttk.Label(ctrl, text="Χρονικό βήμα h (s):").pack(anchor="w")
        ttk.Combobox(ctrl, textvariable=self.h_var, values=[0.2, 0.1, 0.05], state="readonly").pack(fill=tk.X, pady=(0, 8))

        self.theta_var = self._add_entry(ctrl, "Γωνία θ (°):", 80.0)
        self.phi_var = self._add_entry(ctrl, "Γωνία φ (°):", 0.0)
        self.cd_var = self._add_entry(ctrl, "Συντελεστής Cd:", 0.5)
        self.wx_var = self._add_entry(ctrl, "Άνεμος wx (m/s):", 0.0)
        self.wy_var = self._add_entry(ctrl, "Άνεμος wy (m/s):", 12.0)
        self.wz_var = self._add_entry(ctrl, "Άνεμος wz (m/s):", 0.0)

        ttk.Button(ctrl, text="Εκτέλεση Προσομοίωσης", command=self.run_sim).pack(fill=tk.X, pady=12)

        self.metrics_lbl = ttk.Label(ctrl, text="", font=("Consolas", 9), justify="left")
        self.metrics_lbl.pack(anchor="w", pady=8)

        # Δεξί πάνελ γραφημάτων Matplotlib
        self.fig = plt.Figure(figsize=(9, 6), dpi=100)
        self.ax3d = self.fig.add_subplot(121, projection="3d")
        self.ax_v = self.fig.add_subplot(122)

        self.canvas = FigureCanvasTkAgg(self.fig, master=root)
        self.canvas.get_tk_widget().pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

        self.run_sim()

    def _add_entry(self, parent, label, default):
        ttk.Label(parent, text=label).pack(anchor="w")
        var = tk.DoubleVar(value=default)
        ttk.Entry(parent, textvariable=var).pack(fill=tk.X, pady=(0, 6))
        return var

    def run_sim(self):
        t0 = time.perf_counter()
        res = simulate_rocket(
            theta_deg=self.theta_var.get(),
            phi_deg=self.phi_var.get(),
            Cd=self.cd_var.get(),
            wind=(self.wx_var.get(), self.wy_var.get(), self.wz_var.get()),
            h=float(self.h_var.get()),
            method=self.method_var.get(),
        )
        elapsed_ms = (time.perf_counter() - t0) * 1000.0

        self.metrics_lbl.config(
            text=(
                f"z_max:    {res['max_z']:.2f} m (t={res['t_max_z']:.2f}s)\n"
                f"t_flight: {res['t_flight']:.2f} s\n"
                f"x_final:  {res['x_final']:.2f} m\n"
                f"y_final:  {res['y_final']:.2f} m"
            )
        )

        self.ax3d.clear()
        self.ax3d.plot(res["x"], res["y"], res["z"], lw=2, label="Τροχιά")
        idx_max = int(res["z"].argmax())
        self.ax3d.scatter([0], [0], [0], color="green", s=40, label="Εκτόξευση")
        self.ax3d.scatter([res["x"][idx_max]], [res["y"][idx_max]], [res["max_z"]], color="orange", s=50, label="z_max")
        self.ax3d.scatter([res["x_final"]], [res["y_final"]], [0], color="red", s=40, label="Προσγείωση")
        self.ax3d.set_title("3D Τροχιά Πυραύλου")
        self.ax3d.set_xlabel("x (m)")
        self.ax3d.set_ylabel("y (m)")
        self.ax3d.set_zlabel("z (m)")
        self.ax3d.legend(loc="upper left", fontsize=8)

        self.ax_v.clear()
        self.ax_v.plot(res["t"], res["speed"], color="green", lw=2)
        self.ax_v.axvline(8.0, color="red", ls="--", label="tb = 8s")
        self.ax_v.set_title("Μέτρο Ταχύτητας v(t)")
        self.ax_v.set_xlabel("t (s)")
        self.ax_v.set_ylabel("v (m/s)")
        self.ax_v.grid(True, alpha=0.3)
        self.ax_v.legend()

        self.fig.tight_layout()
        self.canvas.draw()


if __name__ == "__main__":
    root = tk.Tk()
    app = RocketApp(root)
    root.mainloop()