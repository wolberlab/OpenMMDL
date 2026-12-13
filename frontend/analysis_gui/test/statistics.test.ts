import assert from 'node:assert/strict';
import {test} from 'node:test';
import {contactRecall, histogram, lifetimes, nextChange, tanimoto, angleGap, torsionSummary, waterResidence} from '../src/compute/derive.ts';
import {methodsText} from '../src/compute/methods.ts';

const bits = (s: string) => Uint8Array.from(s, Number);

test('lifetimes count runs, censor the open one and give the Kaplan–Meier curve', () => {
  const life = lifetimes(bits('110111001'));
  assert.equal(life.events, 3);
  assert.equal(life.censored, 1);
  assert.equal(life.longest, 3);
  assert.deepEqual(life.survival, [[0, 1], [2, 0.5], [3, 0]]);
  assert.equal(life.mean, 2.5);
});

test('lifetimes only look inside the range', () => {
  const life = lifetimes(bits('110111001'), 3, 6);
  assert.deepEqual([life.events, life.censored, life.longest, life.mean], [1, 1, 3, 3]);
  assert.deepEqual(lifetimes(bits('0000')), {events: 0, censored: 0, survival: [[0, 1]], mean: 0, longest: 0});
});

test('tanimoto compares two frames of the fingerprint', () => {
  const features = [{flags: bits('110')}, {flags: bits('100')}, {flags: bits('010')}];
  assert.equal(tanimoto(features, 0, 1), 1 / 3);
  assert.equal(tanimoto(features, 0, 0), 1);
  assert.equal(tanimoto([{flags: bits('00')}], 0, 1), 1);
});

test('nextChange finds the neighbouring frame with another label inside the range', () => {
  const labels = [0, 0, 1, 1, 1, 0, 2];
  assert.equal(nextChange(labels, 0, 1), 2);
  assert.equal(nextChange(labels, 4, -1), 1);
  assert.equal(nextChange(labels, 2, 1, 0, 5), -1);
  assert.equal(nextChange(labels, 6, 1), -1);
});

test('contactRecall is the share of the reference frame interactions kept', () => {
  const features = [{flags: bits('110')}, {flags: bits('101')}, {flags: bits('011')}];
  assert.deepEqual([...contactRecall(features, 0, 3)!], [1, 0.5, 0.5]);
  assert.equal(contactRecall([{flags: bits('01')}], 0, 2), null);
});

test('methodsText names the frames, criteria and threshold', () => {
  const text = methodsText({
    info: {versions: {openmmdl: '1.3.0', plip: '3.0.1', MDAnalysis: '2.10.0'}, engine: 'plip',
      cutoffs: [{name: 'HBOND_DIST_MAX', description: 'hydrogen bonds, donor–acceptor distance', relation: '≤', value: 4.1, unit: 'Å'},
        {name: 'HBOND_DON_ANGLE_MIN', description: 'hydrogen bonds, donor angle', relation: '≥', value: 100, unit: '°'},
        {name: 'WATER_BRIDGE_MINDIST', description: 'water bridges, water–partner distance', relation: '≥', value: 2.5, unit: 'Å'}]},
    ligand: 'LIG', peptide: null, firstFrame: 55, lastFrame: 99, frames: 45, analysedFrames: 99, stride: 1,
    threshold: 40, minTransition: 1, minOccupancy: 30,
    partners: 'protein residue and ligand atom', modes: 42,
  });
  assert.match(text, /OpenMMDL Analysis 1\.3\.0 using PLIP 3\.0\.1/);
  assert.match(text, /45 of 99 analysed frames \(frames 55–99\)/);
  assert.match(text, /hydrogen bonds, donor–acceptor distance ≤ 4\.1 Å; hydrogen bonds, donor angle ≥ 100°; water bridges, water–partner distance ≥ 2\.5 Å/);
  assert.match(text, /at least 40% of the frames, giving 42 binding modes/);
  assert.match(text, /fewer than 30% of the frames are not shown/);
});

test('histogram counts the values of the range into equal bins and clamps the edges', () => {
  assert.deepEqual(histogram([0, 1, 2, 3, 4, 9], 0, 4, 2), [2, 4]);
  assert.deepEqual(histogram([0, 1, 2, 3, 4, -1], 0, 4, 4, 1, 4), [0, 1, 1, 1]);
});

test('water residence counts stays, exchanges and the longest stay inside the range', () => {
  const frames = [10, 20, 30, 40, 50, 60, 70];
  const pairs: [number, number][] = [[10, 5], [20, 5], [30, 7], [50, 7], [60, 7], [70, 9]];
  assert.deepEqual(waterResidence(pairs, frames), {waters: 3, exchanges: 2, meanStay: 1.5, longest: 2, longestWater: 5});
  assert.deepEqual(waterResidence(pairs, frames, 3, 6), {waters: 1, exchanges: 0, meanStay: 2, longest: 2, longestWater: 7});
});

test('torsion summary finds the main sector, also around 0° and across ±180°, and counts jumps', () => {
  assert.equal(angleGap(170, -170), 20);
  const planar = [-20, 10, 25, -5, 30, -15];
  assert.deepEqual(torsionSummary(planar, [0, 1, 2, 3, 4, 5]), {peak: 0, share: 1, jumps: 0});
  const flipping = [175, -178, 179, 60, 65, -177];
  const summary = torsionSummary(flipping, [0, 1, 2, 3, 4, 5]);
  assert.equal(Math.abs(summary.peak), 180);
  assert.equal(summary.share, 4 / 6);
  assert.equal(summary.jumps, 2);
  assert.equal(torsionSummary(flipping, [0, 2, 4]).jumps, 0);
});
