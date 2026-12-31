import matplotlib.pyplot as plt
import numpy as np

cm = 1 / 2.54

def r_c(p):
    return 0.5 * (1 - p)

plt.rcParams["font.size"] = 13
plt.rcParams["font.family"] = "Times New Roman"

p_vals = np.linspace(0, 1.0, 100)
r_vals = r_c(p_vals)

plt.figure(figsize=(17 * cm, 10 * cm), layout='tight')
plt.plot(p_vals, r_vals, color='#333333', linewidth=2, linestyle='-')

p_points = np.array([0.1, 0.2, 0.3, 0.4])
plt.scatter(p_points, r_c(p_points), 
            facecolors='white',
            edgecolors='#333333',
            linewidths=2.0,          
            s=60, 
            marker='o', 
            zorder=5)

plt.xlabel('Концентрация разбавления $p$')
plt.ylabel('Критический параметр $r_c$')

plt.grid(True, linestyle='--', alpha=0.3, color='black')

ax = plt.gca()
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.savefig('rc_vs_p.png', dpi=300, bbox_inches='tight')