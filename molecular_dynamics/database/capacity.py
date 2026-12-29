"""Project raw storage and GPU-days for a homogeneous campaign. No production forecast."""
import argparse
import csv
from pathlib import Path
import math


def positive(value):
    x = float(value)
    if not math.isfinite(x) or x <= 0:
        raise argparse.ArgumentTypeError('expected a positive finite number')
    return x


def count(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError('expected a positive integer')
    return n


def rate():
    table = Path(__file__).resolve().parents[1]/'gpu/diagnosis/results/v12/timing.csv'
    with table.open() as f:
        row, = [r for r in csv.DictReader(f) if (r['control'],r['test'],r['stage'],r['metric'])
                == ('V2','V12','extended','wall_s')]
    return .020*86400/float(row['test_s'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--systems', type=count, default=10000)
    p.add_argument('--replicas', type=count, default=3)
    p.add_argument('--ns', type=positive, default=100, help='production ns per replica')
    p.add_argument('--atoms', type=count, default=8867, help='stored atoms')
    p.add_argument('--stride-ps', type=positive, default=10)
    p.add_argument('--bytes', type=count, default=4, help='bytes per vector component')
    p.add_argument('--fields', type=count, default=1, help='number of 3D vectors per atom')
    p.add_argument('--rate', type=positive, help='aggregate ns per GPU-day before efficiency losses')
    p.add_argument('--efficiency', type=positive, default=1, help='usable fraction of the specified rate')
    p.add_argument('--gpus', type=count, default=1)
    args = p.parse_args()
    if args.efficiency > 1:
        p.error('efficiency must be at most 1')
    per_run = math.floor(args.ns*1000/args.stride_ps)
    if not per_run:
        p.error('no frames at this stride, time zero excluded')
    if args.rate is None:
        print('Illustration only: using 20 ps Villin process time, excluding trajectory storage.')
    r = args.rate or rate()
    runs = args.systems*args.replicas
    frames = runs*per_run
    size = args.atoms*3*args.bytes*args.fields*frames
    days = runs*args.ns/(r*args.efficiency)
    print(f'{runs:,} trajectories, {runs*args.ns/1e6:g} ms, {frames:,} frames (excluding t=0)')
    print(f'{size/1e12:.4f} TB raw vectors, {r:.2f} nominal ns/GPU-day')
    print(f'{days:,.2f} GPU-days, {days/args.gpus:,.2f} days with perfect load balance')


if __name__ == '__main__':
    main()
