"""Definitions shared by GPU execution and offline verification."""
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
ARCH=ROOT/'results'
BASE=(5,42,40,36)
SEEDS=(101,202,303,404,505,606,707,808)
OPTIONS={'V13':BASE,'copy':BASE,'direct':BASE,'split':BASE,'both':BASE,'site':BASE,'sitepair':BASE}
# X,Y,Z ordered from long to short box axis. Small-prime dimensions for VkFFT.
GRIDS={4:[(48,48,40),(54,50,45),(60,56,48),(64,60,54),(72,64,60),(80,72,64)],
       5:[(40,36,32),(40,40,36),(42,40,36),(40,40,40),(45,40,36),(48,40,32),
          (48,40,36),(48,40,40),(48,45,36),(48,48,40),(50,48,40),(48,48,48)],
       6:[(30,28,24),(32,30,27),(32,32,28),(32,32,32),(36,32,30),(36,36,32),(40,36,32)]}
FLAGS={'V13':'000','copy':'000','direct':'100','split':'010','both':'110','site':'101','sitepair':'111'}
for n,grids in GRIDS.items():
    for x,y,z in grids:
        for layout in ('direct','both'):
            key=f'{layout}{n}_{x}_{y}_{z}'
            if (n,x,y,z)!=BASE:
                OPTIONS[key]=(n,x,y,z)
                FLAGS[key]=FLAGS[layout]

PILOT=list(OPTIONS)
FAST={}
for key,shape in [('five',BASE),('fine',(5,48,40,36)),('four',(4,64,60,54))]:
    for label,period,sparse in [('flat',0,0),('rare',0,1),('tick',32,0)]:
        tag=label+key
        FAST[tag]=(1,sparse,period)
        FLAGS[tag]='100' if not period else '000'
        OPTIONS[tag]=shape
for tag,fast,sparse,period in [('lazy',0,0,32),('slower',0,0,128),('tickrare',1,1,32),('regular',1,0,4)]:
    FAST[tag]=(fast,sparse,period)
    FLAGS[tag]='000'
    OPTIONS[tag]=BASE

FINAL=['V13','tickfive','rarefine']

LONG_SEEDS=SEEDS
