import sys, openpyxl, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
repo, out = sys.argv[1], sys.argv[2]
INK, INK2, BLUE, GRAY = '#191919', '#666666', '#257de0', '#c9c9c9'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK2,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})

# 1. degree distribution (log-log)
wb = openpyxl.load_workbook(f'{repo}/Documents/Criteria.xlsx', read_only=True, data_only=True)
deg = [r[2] for r in wb['nodes_by_degree'].iter_rows(min_row=2, values_only=True) if isinstance(r[2], (int, float)) and r[2] > 0]
cnt = collections.Counter(deg)
fig, ax = plt.subplots(figsize=(7, 4.2), dpi=150)
ax.scatter(list(cnt.keys()), list(cnt.values()), s=14, color=BLUE, alpha=.8, linewidths=0)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('Degree (number of interactions)'); ax.set_ylabel('Number of proteins')
ax.grid(True, which='major', color='#eeeeee', lw=.8); ax.set_axisbelow(True)
ax.set_title('Degree distribution of the human PPI network', loc='left', color=INK, fontsize=13, pad=22)
ax.text(0, 1.02, 'log–log scale · most proteins have few interactions; a few hubs have thousands', transform=ax.transAxes, color=INK2, fontsize=9.5, va='bottom')
for k, name in [(5198, 'UBC'), (762, 'TP53')]:
    if k in cnt: ax.annotate(name, (k, cnt[k]), xytext=(0, 8), textcoords='offset points', ha='center', fontsize=9, color=INK)
fig.tight_layout(); fig.savefig(f'{out}/degree_distribution.png', facecolor='white'); plt.close(fig)

# 2. Greedy modularity communities containing colorectal cancer genes
wb = openpyxl.load_workbook(f'{repo}/Documents/Communities/greedy_modularity_excel.xlsx', read_only=True, data_only=True)
rows = list(wb['greedy_modularity'].iter_rows(min_row=2, values_only=True))
size = collections.Counter(r[1] for r in rows)
crc = collections.Counter(r[1] for r in rows if r[3] and 'Colorrectal' in str(r[3]))
items = sorted(crc.items(), key=lambda x: x[1])
fig, ax = plt.subplots(figsize=(7, 4.4), dpi=150)
labels = [f'Community {c}  ({size[c]:,} proteins)' for c, _ in items]
vals = [v for _, v in items]
colors = [BLUE if c == items[-1][0] else GRAY for c, _ in items]
bars = ax.barh(labels, vals, color=colors, height=.7, edgecolor='white', linewidth=2)
for b, v in zip(bars, vals): ax.text(v + .4, b.get_y() + b.get_height()/2, str(v), va='center', fontsize=9, color=INK)
ax.set_xlabel('Known colorectal cancer genes in the community')
ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
ax.set_title('Greedy Modularity: where the known CRC genes fall', loc='left', x=-0.52, color=INK, fontsize=13, pad=22)
ax.text(-0.52, 1.02, f'{len(size)} communities in total · {len(crc)} contain CRC genes · blue: proposed 30-gene module', transform=ax.transAxes, color=INK2, fontsize=9.5, va='bottom')
fig.tight_layout(); fig.savefig(f'{out}/gmc_communities.png', facecolor='white'); plt.close(fig)
print(len(deg), len(size), dict(crc))
