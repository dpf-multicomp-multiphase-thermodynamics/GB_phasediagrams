import matplotlib.pyplot as plt
import numpy as np
import ternary
import os

# Open the file in read mode
with open('elements.dat', 'r') as file:
    # Read the lines of the file
    lines3 = file.readlines()

# Extract the labels from the lines
label1 = lines3[0].strip()
label2 = lines3[1].strip()
label3 = lines3[2].strip()

with open('Filtered_TC_data.dat', 'r') as file:
    lines1 = file.readlines()[2:]

XNirho1 = []
XCrrho1 = []
XFerho1 = []
Gibbsrho1 = []

for line in lines1:
    Values = line.split()
    XNirho1.append(float(Values[0]))
    XCrrho1.append(float(Values[1]))
    Gibbsrho1.append(float(Values[2]))

for i in range(len(XNirho1)):
    XFerho1.append(round(1.0-XNirho1[i]-XCrrho1[i],3))

with open('PhaseInformation.dat', 'r') as file:
    lines11 = file.readlines()[1:]

vertice1 = []
vertice2 = []
vertice3 = []
phnumber = []

for line in lines11:
    Values = line.split()
    vertice1.append(int(Values[1]))
    vertice2.append(int(Values[2]))
    vertice3.append(int(Values[3]))
    phnumber.append(int(Values[4]))

ph2vertice1 = []
ph2vertice2 = []
ph2vertice3 = []
ph1vertice1 = []
ph1vertice2 = []
ph1vertice3 = []

for i in range(len(phnumber)):
    if phnumber[i] == 2:
        ph2vertice1.append(vertice1[i])
        ph2vertice2.append(vertice2[i])
        ph2vertice3.append(vertice3[i])
        
for i in range(len(phnumber)):
    if phnumber[i] == 1:
        ph1vertice1.append(vertice1[i])
        ph1vertice2.append(vertice2[i])
        ph1vertice3.append(vertice3[i])

from mpltern.datasets import get_triangular_grid
from matplotlib.patches import ArrowStyle, FancyArrowPatch
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
from matplotlib._cm import _Set3_data

t1, l1, r1 = get_triangular_grid()
fig = plt.figure(figsize=(16, (16/2.25)))
fig.subplots_adjust(wspace=0.01)
fontsize = 28
ax = fig.add_subplot(121, projection='ternary')
ax.set_facecolor('cyan')
ax.spines['tside'].set_color('black')
ax.spines['lside'].set_color('black')
ax.spines['rside'].set_color('black')
ax.spines['tside'].set_linewidth(3)
ax.spines['lside'].set_linewidth(3)
ax.spines['rside'].set_linewidth(3)

for i in range(len(ph2vertice1)):
    t = [XNirho1[ph2vertice1[i]], XNirho1[ph2vertice2[i]], XNirho1[ph2vertice3[i]]]
    l = [XCrrho1[ph2vertice1[i]], XCrrho1[ph2vertice2[i]], XCrrho1[ph2vertice3[i]]]
    r = [XFerho1[ph2vertice1[i]], XFerho1[ph2vertice2[i]], XFerho1[ph2vertice3[i]]]
    if any(vertex.count(0.0) > 1 for vertex in [t,l,r]):
        continue
    else: 
        ax.fill(t, l, r, alpha=1, color = 'orange')      

ax.text(0.55, 1.05, f"{label2}", horizontalalignment='center', fontsize=fontsize, weight='bold', transform=ax.transAxes)  # Top label
ax.text(-0.11, 0, f"{label3}", verticalalignment='center', fontsize=fontsize, weight='bold', transform=ax.transAxes)  # Left label
ax.text(1.02, -0.08, f"{label1}", verticalalignment='center', fontsize=fontsize, weight='bold', transform=ax.transAxes)  # Right label
ax.taxis.set_label_rotation_mode('horizontal')
ax.laxis.set_label_rotation_mode('horizontal')
ax.raxis.set_label_rotation_mode('horizontal')
ax.taxis.set_label_position('corner')
ax.laxis.set_label_position('corner')
ax.raxis.set_label_position('corner')
tick_labels = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
ax.taxis.set_ticks(tick_labels)
ax.laxis.set_ticks(tick_labels)
ax.raxis.set_ticks(tick_labels)
ax.taxis.set_tick_params(colors='black', width = 3, size = 10)
ax.laxis.set_tick_params(colors='black', width = 3, size = 10)
ax.raxis.set_tick_params(colors='black', width = 3, size = 10)
for tick in ax.taxis.get_major_ticks() + ax.laxis.get_major_ticks() + ax.raxis.get_major_ticks():
    tick.label.set_fontsize(fontsize-4)

arrowstyle = ArrowStyle('simple', head_length=10, head_width=5)
kwargs_arrow = {
    'transform': ax.transAxes,  # Used with ``ax.transAxesProjection``
    'arrowstyle': arrowstyle,
    'linewidth': 2,
    'clip_on': False,  # To plot arrows outside triangle
    'zorder': -20,  # Very low value not to hide e.g. tick labels.
}
arrow_offset = -0.045
lowarrow = 0.35
higharrow = 0.65
# Start of arrows in barycentric coordinates.
ta = [lowarrow + arrow_offset-0.005, -0.1 + arrow_offset-0.005, higharrow + arrow_offset-0.005]
la = [higharrow + arrow_offset, lowarrow + arrow_offset, -0.1 + arrow_offset]
ra = [-0.1 + arrow_offset-0.01, higharrow + arrow_offset-0.01, lowarrow + arrow_offset-0.01]

# End of arrows in barycentric coordinates.
tb = [higharrow + arrow_offset-0.005, -0.1 + arrow_offset-0.005, lowarrow + arrow_offset-0.005]
lb = [lowarrow + arrow_offset, higharrow + arrow_offset, -0.1 + arrow_offset]
rb = [-0.1 + arrow_offset-0.01, lowarrow + arrow_offset-0.01, higharrow + arrow_offset-0.01]
# This transforms the above barycentric coordinates to the original Axes
# coordinates. In combination with ``ax.transAxes``, we can plot arrows fixed
# to the Axes coordinates.
f = ax.transAxesProjection.transform
tarrow = FancyArrowPatch(f(ta), f(tb), ec='black', fc='black', **kwargs_arrow)
larrow = FancyArrowPatch(f(la), f(lb), ec='black', fc='black', **kwargs_arrow)
rarrow = FancyArrowPatch(f(ra), f(rb), ec='black', fc='black', **kwargs_arrow)
ax.add_patch(tarrow)
ax.add_patch(larrow)
ax.add_patch(rarrow)

# To put the axis-labels at the positions consistent with the arrows above, it
# may be better to put the axis-label-text directly as follows rather than
# using e.g.  ax.set_tlabel.
kwargs_label = {
    'transform': ax.transTernaryAxes,
    'backgroundcolor': 'w',
    'ha': 'center',
    'va': 'center',
    'rotation_mode': 'anchor',
    'zorder': -19,  # A bit higher on arrows, but still lower than others.
}

# Put axis-labels on the midpoints of arrows.
tpos = (ta[0] + tb[0]) * 0.5, (ta[1] + tb[1]) * 0.5, (ta[2] + tb[2]) * 0.5
lpos = (la[0] + lb[0]) * 0.5, (la[1] + lb[1]) * 0.5, (la[2] + lb[2]) * 0.5
rpos = (ra[0] + rb[0]) * 0.5, (ra[1] + rb[1]) * 0.5, (ra[2] + rb[2]) * 0.5

ax.text(*tpos, f"X$_{{{label2}}}$"  , color='black', rotation=-60, **kwargs_label, fontsize = fontsize)
ax.text(*lpos, f"X$_{{{label3}}}$" , color='black', rotation= 60, **kwargs_label, fontsize = fontsize)
ax.text(*rpos, f"X$_{{{label1}}}$", color='black', rotation=  0, **kwargs_label, fontsize = fontsize)

ax.taxis.set_major_locator(MultipleLocator(0.1))
ax.laxis.set_major_locator(MultipleLocator(0.1))
ax.raxis.set_major_locator(MultipleLocator(0.1))
ax.taxis.set_minor_locator(AutoMinorLocator(1))
ax.laxis.set_minor_locator(AutoMinorLocator(1))
ax.raxis.set_minor_locator(AutoMinorLocator(1))
ax.triplot(t1, l1, r1, linewidth = 0.5, color = 'gray', alpha = 0.2)
plt.tight_layout()
plt.savefig('PhaseDiagram.png', bbox_inches='tight', pad_inches=0.1, dpi=600)