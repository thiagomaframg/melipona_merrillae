#!/bin/bash
# Snail plot em TIFF: refaz o SVG com o mesmo comando usado em 81_blobtools (só lê o BlobDir) e rasteriza o vetor.
set -euo pipefail
P=~/projetos/asf/seminigra
O=$P/89_manuscrito/figuras
B=~/bin/anaconda3/envs/blobtoolkit/bin
mkdir -p $O/snail_tmp
$B/blobtools view --plot --view snail --format svg --out $O/snail_tmp $P/81_blobtools/Mmerrillae_75final
SVG=$(ls $O/snail_tmp/*.snail.svg)
~/bin/anaconda3/envs/busco/bin/rsvg-convert -w 2128 -h 2128 -b white $SVG -o $O/snail_tmp/snail.png
~/bin/anaconda3/bin/python3 -I -c "
from PIL import Image
im = Image.open('$O/snail_tmp/snail.png').convert('RGB')
im.save('$O/Figure_snail_plot.tif', compression='tiff_lzw', dpi=(300, 300))
print(im.size)"
cp $SVG $O/Figure_snail_plot.svg
cmp -s $SVG $P/81_blobtools/Mmerrillae_75final.snail.svg && echo "SVG idêntico ao de 81_blobtools" || echo "SVG difere do de 81_blobtools"
rm -r $O/snail_tmp
