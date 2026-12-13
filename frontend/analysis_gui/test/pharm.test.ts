import assert from 'node:assert/strict';
import {test} from 'node:test';
import type {PharmFeature} from '../src/core/api.ts';
import {densityGrid, planeAxes, toPml, vectorEnds} from '../src/compute/pharm.ts';

const acceptor: PharmFeature = {id: '161PHEA_4221_Acceptor_hbond', type: 'HBA', ligand: [1, 2, 3], partner: [4, 6, 3], frames: 5};
const donor: PharmFeature = {...acceptor, id: '12SERA_4210_Donor_hbond', type: 'HBD'};
const ring: PharmFeature = {id: '98PHEA_4194,4195_pistacking', type: 'AR', ligand: [0, 0, 0], partner: [0, 0, -2], frames: 3};
const salt: PharmFeature = {id: '166ARGA_4221,4220_Carboxylate_NI_saltbridge', type: 'NI', ligand: [1, 1, 1], partner: null, frames: 2};

test('acceptors point from the protein to the ligand, donors the other way', () => {
  assert.deepEqual(vectorEnds(acceptor), [[4, 6, 3], [1, 2, 3]]);
  assert.deepEqual(vectorEnds(donor), [[1, 2, 3], [4, 6, 3]]);
});

test('plane axes are orthonormal and perpendicular to the normal', () => {
  const n: [number, number, number] = [0, 0.6, 0.8];
  const [u, v] = planeAxes(n);
  const dot = (a: number[], b: number[]) => a.reduce((s, x, i) => s + x * b[i], 0);
  for (const [a, b] of [[u, n], [v, n], [u, v]]) assert.ok(Math.abs(dot(a, b)) < 1e-9);
  assert.ok(Math.abs(dot(u, u) - 1) < 1e-9 && Math.abs(dot(v, v) - 1) < 1e-9);
});

test('toPml writes LigandScout points, vectors and planes', () => {
  const pml = toPml([acceptor, ring, salt], 'LIG_complex');
  assert.match(pml, /^<\?xml/);
  assert.match(pml, /<vector name="HBA" featureId="161PHEA_4221_Acceptor_hbond" pointsToLigand="true"/);
  assert.match(pml, /<origin x3="4" y3="6" z3="3" tolerance="1.9499999" \/><target x3="1" y3="2" z3="3" tolerance="1.5" \/>/);
  assert.match(pml, /<plane name="AR"[^>]*><position x3="0" y3="0" z3="0" tolerance="0.9" \/><normal x3="0" y3="0" z3="1"/);
  assert.match(pml, /<point name="NI" featureId="166ARGA_4221,4220_Carboxylate_NI_saltbridge"[^>]* id="feature3">/);
  assert.equal(toPml([{...salt, id: 'a<b'}], 'x').includes('featureId="a&lt;b"'), true);
});

test('density peaks at the share of frames a point occupies', () => {
  // 3σ padding is a whole number of 0.6 Å cells, so grid points fall on the input points.
  const grid = densityGrid([[0, 0, 0], [0, 0, 0], [6, 6, 6]], 4, 0.6, 0.6)!;
  const at = (p: number[]) => {
    const [i, j, k] = p.map((x, a) => Math.round((x - grid.origin[a]) / grid.spacing));
    return grid.data[i + grid.nx * (j + grid.ny * k)];
  };
  assert.ok(Math.abs(at([0, 0, 0]) - 0.5) < 1e-6);
  assert.ok(Math.abs(at([6, 6, 6]) - 0.25) < 1e-6);
  assert.ok(at([3, 3, 3]) < 1e-6);
  assert.equal(densityGrid([], 4), null);
});
