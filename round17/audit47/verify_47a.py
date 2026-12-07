#!/usr/bin/env python3
"""Exact read-only replay of the fixed 47a candidate and its round-10 prefix."""

import hashlib
import json
import re
import sys
from bisect import bisect_left, bisect_right
from dataclasses import dataclass, replace
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASELINE_DIR = 'round17/upstream/pinho/c47/round10/certificates/'
BASELINE = BASELINE_DIR + 'c47_3537atoms_1.7070088508278.json'
INPUTS = {'round17/47a-preview-' + suffix + '.json'
          for suffix in ('candidate', 'extra', 'result')} | {BASELINE}
PUBLIC_Q = Fraction(
    '71490162176050455516978144942234743464163519001788796704943829/'
    '41880369947337325680536644258650678468647321600000000000000000'
)
# Published round-10 finite_pinho.json at b0305555150c667fff78de0436c8066015c0065a.
PUBLIC_FINITE = Fraction(
    '101451883229446825116877689420081259201893224773122841314892539437357059053790090147528309/'
    '59432546691394460530032609331082846840789946219662930717655254461877059584000000000000000'
)
PUBLIC_N = 188354898718809
PUBLIC_H = 2
PUBLIC_EPS = Fraction('804805843850065835299/4263923838306571196752659241500672000000000000000')


@dataclass(frozen=True)
class Witness:
    box: tuple
    rectangle: tuple
    radius: int


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def distinct_keys(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate JSON key')
    return result


def rational(value):
    require(isinstance(value, str) and re.fullmatch(r'-?[0-9]+(?:/[1-9][0-9]*)?', value),
            f'invalid rational {value!r}')
    return Fraction(value)


def vector(values, size):
    require(isinstance(values, list) and len(values) == size, f'expected vector of size {size}')
    return tuple(map(rational, values))


def scaled(value, denominator):
    return value.numerator * (denominator // value.denominator)


def read_inputs():
    manifest = {}
    for line in (HERE / 'CANDIDATE-SHA256SUMS').read_text().splitlines():
        digest, name = line.split()
        require(name not in manifest, f'duplicate manifest path {name}')
        manifest[name] = digest
    require(manifest.keys() == INPUTS, 'fixed manifest file set differs')
    documents = {}
    for name, digest in manifest.items():
        data = (HERE.parent.parent / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, f'SHA-256 mismatch: {name}')
        print(f'SHA-256 {digest}  {name} OK')
        documents[name] = json.loads(data, object_pairs_hook=distinct_keys)
    return documents


def check_schema(certificate):
    require(certificate.keys() == {'format', 'measure', 'witnesses'}, 'certificate fields')
    require(certificate['format'] == 'c47-witness-rectangles-v1', 'certificate version')
    require(certificate['measure'].keys() == {'Px', 'Py', 'lam', 'pts'}, 'measure fields')


def integer_geometry(certificate):
    measure = certificate['measure']
    require(rational(measure['lam']) == 1, 'expected level lambda = 1')
    periods = tuple(rational(measure[axis]) for axis in ('Px', 'Py'))
    atoms = [vector(row, 3) for row in measure['pts']]
    witnesses = []
    for row in certificate['witnesses']:
        require(row.keys() == {'box', 'rectangle', 'radius'}, 'witness fields')
        witnesses.append((vector(row['box'], 4), vector(row['rectangle'], 4), rational(row['radius'])))

    grid = lcm(*(v.denominator for v in periods),
               *(v.denominator for x, y, _ in atoms for v in (x, y)),
               *(v.denominator for box, rect, radius in witnesses for v in (*box, *rect, radius)))
    mass_grid = lcm(*(w.denominator for _, _, w in atoms))
    px, py = (scaled(p, grid) for p in periods)
    require(px > 0 and py > 0 and atoms and witnesses, 'empty measure, empty witnesses or invalid periods')
    integer_atoms = [(scaled(x, grid), scaled(y, grid), scaled(w, mass_grid)) for x, y, w in atoms]
    require(all(0 <= x < px and 0 <= y < py and w > 0 for x, y, w in integer_atoms),
            'an atom is outside the half-open base tile or has nonpositive mass')
    integer_witnesses = [Witness(tuple(scaled(v, grid) for v in box),
                                 tuple(scaled(v, grid) for v in rect), scaled(radius, grid))
                         for box, rect, radius in witnesses]
    return grid, mass_grid, px, py, integer_atoms, integer_witnesses


def periodic_masses(atoms, boxes, px, py):
    """Split closed box queries by half-open tiles, then sweep the base tile once."""
    ys = sorted({y for _, y, _ in atoms})
    points = iter(sorted(atoms))
    point = next(points, None)
    events = []
    bounds = [0, 0, 0, 0]
    for index, (left, right, bottom, top) in enumerate(boxes):
        require(left <= right and bottom <= top, f'inverted box at witness {index + 1}')
        first_x, last_x = left // px, right // px
        first_y, last_y = bottom // py, top // py
        bounds = [min(bounds[0], first_x), max(bounds[1], last_x),
                  min(bounds[2], first_y), max(bounds[3], last_y)]
        for ty in range(first_y, last_y + 1):
            lo = bisect_left(ys, bottom - ty * py)
            hi = bisect_right(ys, top - ty * py)
            if lo == hi:
                continue
            for tx in range(first_x, last_x + 1):
                # Prefix sums at r and l-1 include atoms on both edges of [l,r].
                events.append((right - tx * px, index, lo, hi, 1))
                events.append((left - tx * px - 1, index, lo, hi, -1))

    tree = [0] * (len(ys) + 1)

    def prefix(count):
        total = 0
        while count:
            total += tree[count]
            count -= count & -count
        return total

    masses = [0] * len(boxes)
    for x, index, lo, hi, sign in sorted(events):
        while point is not None and point[0] <= x:
            _, y, weight = point
            pos = bisect_left(ys, y) + 1
            while pos < len(tree):
                tree[pos] += weight
                pos += pos & -pos
            point = next(points, None)
        masses[index] += sign * (prefix(hi) - prefix(lo))
    return masses, bounds, len(events) // 2


def witness_slack(witness, mass, grid, mass_grid, px, py, number):
    r = witness.radius
    a, b, c, d = witness.box
    u, v, s, t = witness.rectangle
    require(r > 0 and 0 <= u < v <= px and 0 <= s < t <= py,
            f'nonpositive radius or invalid rectangle at witness {number}')
    require(u >= b - r and v <= a + r and s >= d - r and t <= c + r,
            f'box not contained in every centered square at witness {number}')
    slack = mass * grid**2 - 4 * r**2 * mass_grid
    require(slack > 0, f'strict mass fails at witness {number}')
    return slack


def union_area(rectangles):
    """Exact sweep of x slabs with y coverage counts on compressed intervals."""
    ys = sorted({y for _, _, lo, hi in rectangles for y in (lo, hi)})
    y_index = {y: i for i, y in enumerate(ys)}
    events = []
    for left, right, bottom, top in rectangles:
        lo, hi = y_index[bottom], y_index[top]
        events.extend([(left, lo, hi, 1), (right, lo, hi, -1)])
    covered = [0] * (4 * len(ys))
    count = [0] * len(covered)

    def update(node, lo, hi, start, stop, delta):
        if start <= lo and hi <= stop:
            count[node] += delta
        else:
            mid = (lo + hi) // 2
            if start < mid:
                update(2 * node, lo, mid, start, stop, delta)
            if mid < stop:
                update(2 * node + 1, mid, hi, start, stop, delta)
        if count[node]:
            covered[node] = ys[hi] - ys[lo]
        elif hi - lo == 1:
            covered[node] = 0
        else:
            covered[node] = covered[2 * node] + covered[2 * node + 1]

    area = 0
    previous = min(events)[0]
    for x, start, stop, delta in sorted(events):
        area += (x - previous) * covered[1]
        update(1, 0, len(ys) - 1, start, stop, delta)
        previous = x
    require(covered[1] == 0, 'union sweep ends with active coverage')
    return area


def finite_ratio(q, witnesses, masses, grid, mass_grid, px, py, side, border, eps, label):
    require(type(side) is int and type(border) is int and side > 2 * border >= 0 and eps > 0,
            f'{label}: invalid block parameters')
    max_radius = max(w.radius for w in witnesses)
    require(border * min(px, py) > max_radius, f'{label}: radius exceeds boundary margin')
    # Every closed box in every retained inner cell stays within the finite tile block.
    for number, w in enumerate(witnesses, 1):
        a, b, c, d = w.box
        require(-border <= a // px <= b // px <= border and -border <= c // py <= d // py <= border,
                f'{label}: witness {number} needs an omitted tile')

    smear_grid = lcm(grid, eps.denominator)
    epsilon = scaled(eps, smear_grid)
    factor = smear_grid // grid
    smeared_slacks = []
    for number, (w, mass) in enumerate(zip(witnesses, masses), 1):
        radius = w.radius * factor + epsilon
        slack = mass * smear_grid**2 - 4 * radius**2 * mass_grid
        require(slack > 0, f'{label}: smoothing breaks strict mass at witness {number}')
        smeared_slacks.append(slack)
    weakest = min(range(len(witnesses)), key=smeared_slacks.__getitem__)
    print(f'{label}: N={side}, h={border}, inner_side={side - 2 * border}, epsilon={eps}')
    print(f'{label}: Rmax={Fraction(max_radius, grid)}')
    show(f'{label}: minimum smoothed slack at witness {weakest + 1}',
         Fraction(smeared_slacks[weakest], mass_grid * smear_grid**2))
    return q * Fraction(side - 2 * border, side)**2


def show(label, number, precision=65):
    with localcontext() as context:
        context.prec = precision
        decimal = Decimal(number.numerator) / Decimal(number.denominator)
    print(f'{label} = {number}\n  {decimal}')


def run():
    docs = read_inputs()
    candidate = docs['round17/47a-preview-candidate.json']
    baseline = docs[BASELINE]
    extra = docs['round17/47a-preview-extra.json']
    claim = docs['round17/47a-preview-result.json']
    check_schema(candidate)
    check_schema(baseline)
    base_count = len(baseline['witnesses'])
    require(candidate['measure'] == baseline['measure'] and
            candidate['witnesses'] == baseline['witnesses'] + extra,
            'candidate is not the fixed baseline and extra-witness extension')
    grid, mass_grid, px, py, atoms, witnesses = integer_geometry(candidate)
    require(type(claim['atoms']) is int and type(claim['rectangles']) is int and
            (len(atoms), len(witnesses)) == (claim['atoms'], claim['rectangles']), 'claimed counts differ')
    mass_units = sum(w for _, _, w in atoms)
    cell_mass = Fraction(mass_units, mass_grid)
    print(f'atoms={len(atoms)}, witnesses={len(witnesses)} = {base_count} + {len(extra)}')
    print(f'Px={Fraction(px, grid)}, Py={Fraction(py, grid)}, cell_mass={cell_mass}')
    print(f'coordinate_denominator={grid}, mass_denominator={mass_grid}')

    # Closed endpoints on seams: weights 2 and 3 repeat at x=0,5 (mod 10), y=0 (mod 10).
    check, _, _ = periodic_masses([(0, 0, 2), (5, 0, 3)], [(-5, 10, 0, 0), (0, 0, -10, 10)], 10, 10)
    require(check == [10, 6], 'closed seam regression')
    require(union_area([(0, 4, 0, 2), (2, 6, 1, 3), (4, 6, 0, 1)]) == 16,
            'union sweep regression')
    masses, tiles, pieces = periodic_masses(atoms, [w.box for w in witnesses], px, py)
    print(f'box_tile_ranges x={tiles[:2]}, y={tiles[2:]}, queries_with_y_support={pieces}')
    slacks = [witness_slack(w, m, grid, mass_grid, px, py, index)
              for index, (w, m) in enumerate(zip(witnesses, masses), 1)]
    weakest = min(range(len(slacks)), key=slacks.__getitem__)
    show(f'minimum unsmoothed slack at witness {weakest + 1}',
         Fraction(slacks[weakest], mass_grid * grid**2))

    rectangles = [w.rectangle for w in witnesses]
    areas = []
    for rects in (rectangles[:base_count], rectangles):
        area = union_area(rects)
        require(area == union_area([(lo, hi, left, right) for left, right, lo, hi in rects]),
                'transposed union sweep disagrees')
        require(0 < area <= px * py, 'union area outside the tile area')
        areas.append(Fraction(area, grid**2))
    baseline_q, q = (area / cell_mass for area in areas)
    require(baseline_q == PUBLIC_Q, 'round-10 periodic ratio differs from published exact gate')
    require(q == rational(claim['periodic']), 'candidate periodic fraction differs from claim')
    show('round-10 union area', areas[0])
    show('candidate union area', areas[1])
    show('round-10 periodic gate', baseline_q)
    show('candidate periodic ratio', q)

    round10_finite = finite_ratio(baseline_q, witnesses[:base_count], masses[:base_count], grid, mass_grid, px, py,
                                 PUBLIC_N, PUBLIC_H, PUBLIC_EPS, 'round-10')
    require(Fraction('1.7070088508278') < round10_finite < baseline_q and round10_finite == PUBLIC_FINITE,
            'round-10 finite mismatch')
    show('round-10 finite ratio', round10_finite)

    side, border = claim['cells'], claim['border_cells']
    finite = finite_ratio(q, witnesses, masses, grid, mass_grid, px, py,
                          side, border, rational(claim['smear']), 'candidate')
    require(finite == rational(claim['finite']), 'finite fraction differs from claim')
    places = len(claim['decimal'].split('.')[1])
    require(finite != 0 and abs(finite - Fraction(claim['decimal'])) <= Fraction(1, 2 * 10**places),
            'finite decimal differs from claim at supplied precision')
    require(finite > baseline_q, 'finite candidate fails strongest periodic gate')
    show('finite function L1 norm', side**2 * cell_mass)
    print(f'number of smeared summands={side**2 * len(atoms)}')
    show('candidate finite ratio', finite, 82)
    show('finite minus round-10 periodic', finite - baseline_q)
    show('finite minus round-10 finite', finite - round10_finite)
    show('periodic minus round-10 periodic', q - baseline_q)

    # Increasing the radius preserves containment, so this change isolates the mass condition.
    invalid_r = isqrt((masses[weakest] * grid**2) // (4 * mass_grid)) + 1
    witness = replace(witnesses[weakest], radius=invalid_r)
    expected = f'strict mass fails at witness {weakest + 1}'
    try:
        witness_slack(witness, masses[weakest], grid, mass_grid, px, py, weakest + 1)
    except ValueError as error:
        require(str(error) == expected, f'tamper rejected for unexpected reason: {error}')
        print(f'rejected radius-only tamper: witness={weakest + 1}, new_r={Fraction(invalid_r, grid)}, {error}')
    else:
        raise ValueError('mass-violating tamper was accepted')
    print('PASS: exact certificate, finite construction and strict improvement')


if __name__ == '__main__':
    try:
        run()
    except (ValueError, OSError, KeyError, TypeError, IndexError) as error:
        sys.exit(f'FAIL: {error}')
