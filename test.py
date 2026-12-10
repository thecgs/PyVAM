import pyvam
import  matplotlib.pyplot as plt

#exmaple1
print("example1")
fig, ax = pyvam.draw_circos_MT("NC_012920.1", colors="OGDRAW", output="./figs/Fig.1.png", dpi=72)

#example2
print("example2")
fig, ax = pyvam.draw_circos_MT("MK804157", colors="OGDRAW", output="./figs/Fig.2.png", dpi=72)

#example3
print("example3")
fig, axs = plt.subplots(1, 3, figsize=(20, 20/3), subplot_kw={'projection':'polar'})
plt.subplots_adjust(wspace=0.3)

pyvam.draw_circos_MT(file="OP311642", colors="Chen", radius=20, GC_radius=10, gene_label_size=5, show_info=True, show_legend=False, axes=axs[0], info_fontsize=6, start='tRNA-Phe')
pyvam.draw_circos_MT(file="OP289102", colors="Chen", radius=20, GC_radius=10, gene_label_size=5, show_info=True, show_legend=False, axes=axs[1], info_fontsize=6, start='tRNA-Phe')
pyvam.draw_circos_MT(file="OP311642", colors="Chen", radius=20, gene_label_size=5, show_info=False,show_legend=False, show_GC_circos=False, axes=axs[2], start='tRNA-Phe')
pyvam.draw_circos_MT(file="OP289102", colors="Chen", radius=17, gene_label_size=5, gene_label_position='inner', show_gene_label=True, show_info=False,show_legend=False, show_GC_circos=False, axes=axs[2], start='tRNA-Phe')

pyvam.add_tag(axs=axs, by_row=True)

axs[2].text(0.5, 0.5, s="Outer circle: Meghimatium pictum\nInner circle: Succinea arundinetorum", size=6, ha='center', va='center', style='italic')

fig.savefig("./figs/Fig.3.png", bbox_inches='tight', dpi=300)

#example4
print("example4")
pyvam.draw_linear_MT_nonproportional(files=["MK804148", "MK804158","MK804149", "MK804157"], 
                      start='ND1', add_id=True, dpi=72, force_reoriented=True,
                      output="./figs/Fig.4.png")
#example5
print("example5")
pyvam.draw_linear_MT(files=["MK804148", "MK804158","MK804149", "MK804157"], 
                      start='ND1', add_id=True, dpi=72, force_reoriented=True,
                      output="./figs/Fig.5.png")
#example6
print("example6")
pyvam.draw_linear_MT_nonproportional_interactive(files=["MK804148", "MK804158", "MK804149", "MK804157"],
                                                  start='COX1', add_id=True, force_reoriented=True,output="./figs/Fig.6.html")

pyvam.draw_linear_MT_interactive(files=["MK804148", "MK804158","MK804149", "MK804157"], 
                                  start='COX1', add_id=True, force_reoriented=True,
                                  output="./figs/Fig.7.html")

#example7
print("example7")
import pyvam
import matplotlib.pyplot as plt
fig, axs = plt.subplots(2, 5, figsize=(15, 5), subplot_kw={'projection':'polar'})
axes = [a for ax in axs for a in ax]
themes = ["Chen", "Tan", "OGDRAW", "MitoFish", "MitoFish1", "MitoZ", "Chloroplot", "Grey", "IGV", "gggenes"]

for theme, ax in zip(themes, axes):
    pyvam.draw_circos_MT("NC_012920.1", colors=theme, radius=12, show_gene_label=False,
                              show_info=False, show_legend=False, show_GC_circos=False, axes=ax)
    ax.text(0.5, 0.5, s=theme, ha='center', va='center')

fig.savefig("./figs/Fig.9.png", bbox_inches='tight', dpi=72)


# Example 8: chloroplast map with labels placed by strand.
print("example8")
import pyvam
fig, ax = pyvam.draw_circos_MT(
    "NC_000932.1",
    colors="OGDRAW_CP",
    GC_circos_bin=300,
    GC_circos_step=300,
    GC_radius=13,
    gene_label_position="strand",
    show_label_lines=True,
    avoid_label_overlap=True,
    dpi=300,
    output="./figs/Fig.8.png",
)
