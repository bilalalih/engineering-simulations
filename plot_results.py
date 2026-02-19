import pandas as pd
import matplotlib.pyplot as plt

# 1. Load the Data
try:
  data = pd.read_csv('./build/msd_pid.csv')
except FileNotFoundError:
  print("Error: msd_pid.csv not found. Run the C++ simulation first")
  exit()

# 2. Setup the figure
fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
plt.subplots_adjust(hspace=0.3)

# --- Subplot 1: Position vs Target ---
ax1.plot(data['t'], data['x_target'], 'r--', label='Target(Setpoint)', alpha=0.8)
ax1.plot(data['t'], data['x'], 'b-', label='Actual Position (x)', linewidth=2)
ax1.set_ylabel('Position (m)')
ax1.set_title('PID Control: Step Response')
ax1.legend(loc='upper right')
ax1.grid(True, linestyle=':', alpha=0.6)

# --- Subplot 2: Control Effort (u) ---
ax2.plot(data['t'], data['u'], 'g-', label='Control Force (u)')
ax2.axhline(y=20, color='k', linestyle='--', alpha=0.3, label='Saturation Limit')
ax2.axhline(y=-20, color='k', alpha=0.3)
ax2.set_ylabel('Force (N)')
ax2.set_title('Contol Effort (u)')
ax2.legend(loc='upper right')
ax2.grid(True, linestyle=':', alpha=0.6)

# --- Subplot 3: Energy (E) ---
ax3.plot(data['t'], data['E'], 'm-', label='Total Energy')
ax3.set_ylabel('Energy (J)')
ax3.set_xlabel('Time (s)')
ax3.set_title('System Energy over Time')
ax3.legend(loc='upper right')
ax3.grid(True, linestyle=':', alpha=0.6)

# 3. Save and Show
plt.savefig('msd_results.png', dpi=300)
print("Plot saved as msd_results.png")
plt.show()
