import { assertTruthy } from '@fishka/assertions';
import { TreeNode } from './types';

/**
 * A tree built from distances.
 *
 * Its leaves carry no names: a leaf is tied to what it was built from by its `id`, which is the
 * index of its row in the matrix. Names are whoever holds the rows to give — two rows may share a
 * name, and an index cannot be mistaken for one. Inner nodes take the ids after the leaves.
 */
export interface BuiltTree {
  readonly root: TreeNode;
  /** Whether the root is a claim about ancestry. NJ's is not: it is only where the drawing starts. */
  readonly rooted: boolean;
}

/** Distances to build a tree from: `size × size`, symmetric, zero on the diagonal. */
export interface DistanceMatrix {
  readonly size: number;
  readonly values: ArrayLike<number>;
}

/** A node under construction. */
interface OpenNode {
  id: number;
  length?: number;
  children: OpenNode[];
}

/**
 * Neighbor joining (Saitou & Nei 1987, in the form of Studier & Keppler 1988).
 *
 * The tree is UNROOTED: its root has three children — the three clusters left when joining stops —
 * and stands for no ancestor. Branch lengths are kept as computed, negative ones included: a
 * negative length is what the method answers when the distances do not fit a tree, and clipping it
 * would change the distances the tree stands for.
 *
 * Ties are broken by the order of the rows — the first pair, by the smaller then the larger index.
 * The same matrix therefore gives the same tree; a caller that wants the same tree whatever order
 * its rows are in gives them in an order of its own making.
 *
 * Cubic in the number of rows; the matrix is not changed.
 */
export function neighborJoining(distances: DistanceMatrix): BuiltTree {
  // A working copy: joining rewrites the matrix as it goes.
  const { size, d } = checkedCopy(distances);
  if (size <= 2) return smallTree(d, size, false);

  const node: OpenNode[] = Array.from({ length: size }, (_, id) => ({ id, children: [] }));
  /** Slots still to be joined, in ascending order. A join keeps the smaller slot for the new cluster. */
  const active = Array.from({ length: size }, (_, index) => index);
  const total = new Float64Array(size);
  for (let i = 0; i < size; i++) {
    let sum = 0;
    for (let j = 0; j < size; j++) sum += d[i * size + j];
    total[i] = sum;
  }
  let nextId = size;

  while (active.length > 3) {
    const count = active.length;
    let best = Infinity;
    let bestA = 0;
    let bestB = 1;
    for (let a = 0; a < count; a++) {
      const i = active[a];
      const row = i * size;
      const rowTotal = total[i];
      for (let b = a + 1; b < count; b++) {
        const j = active[b];
        const q = (count - 2) * d[row + j] - rowTotal - total[j];
        if (q < best) {
          best = q;
          bestA = a;
          bestB = b;
        }
      }
    }
    const i = active[bestA];
    const j = active[bestB];
    const dij = d[i * size + j];
    const lengthI = dij / 2 + (total[i] - total[j]) / (2 * (count - 2));
    node[i].length = lengthI;
    node[j].length = dij - lengthI;
    const joined: OpenNode = { id: nextId++, children: [node[i], node[j]] };

    // The new cluster takes slot i; its distances replace i's, and the totals follow.
    let joinedTotal = 0;
    for (const k of active) {
      if (k === i || k === j) continue;
      const dk = (d[i * size + k] + d[j * size + k] - dij) / 2;
      total[k] += dk - d[i * size + k] - d[j * size + k];
      d[i * size + k] = d[k * size + i] = dk;
      joinedTotal += dk;
    }
    total[i] = joinedTotal;
    node[i] = joined;
    active.splice(bestB, 1);
  }

  // Three clusters are left: they meet at one point, each on a limb of its own.
  const [a, b, c] = active;
  const ab = d[a * size + b];
  const ac = d[a * size + c];
  const bc = d[b * size + c];
  node[a].length = (ab + ac - bc) / 2;
  node[b].length = (ab + bc - ac) / 2;
  node[c].length = (ac + bc - ab) / 2;
  return { root: { id: nextId, children: [node[a], node[b], node[c]] }, rooted: false };
}

/**
 * UPGMA: the two closest clusters are joined, and the distance from the new cluster to another is
 * the average over all pairs of their rows — every row counts once, however the cluster was built.
 *
 * The tree is ROOTED and ultrametric: every leaf is as far from the root as every other. That is
 * the method's assumption — the same rate of change on every lineage — not a finding.
 *
 * Ties are broken by the order of the rows, as in {@link neighborJoining}. Cubic; the matrix is not
 * changed.
 */
export function upgma(distances: DistanceMatrix): BuiltTree {
  const { size, d } = checkedCopy(distances);
  if (size <= 2) return smallTree(d, size, true);

  const node: OpenNode[] = Array.from({ length: size }, (_, id) => ({ id, children: [] }));
  const active = Array.from({ length: size }, (_, index) => index);
  /** Rows in the cluster of each slot, and the height its node stands at. */
  const members = new Float64Array(size).fill(1);
  const height = new Float64Array(size);
  let nextId = size;

  while (active.length > 1) {
    const count = active.length;
    let best = Infinity;
    let bestA = 0;
    let bestB = 1;
    for (let a = 0; a < count; a++) {
      const row = active[a] * size;
      for (let b = a + 1; b < count; b++) {
        const distance = d[row + active[b]];
        if (distance < best) {
          best = distance;
          bestA = a;
          bestB = b;
        }
      }
    }
    const i = active[bestA];
    const j = active[bestB];
    const joinedHeight = d[i * size + j] / 2;
    node[i].length = joinedHeight - height[i];
    node[j].length = joinedHeight - height[j];
    const joined: OpenNode = { id: nextId++, children: [node[i], node[j]] };

    const weightI = members[i];
    const weightJ = members[j];
    for (const k of active) {
      if (k === i || k === j) continue;
      const dk = (d[i * size + k] * weightI + d[j * size + k] * weightJ) / (weightI + weightJ);
      d[i * size + k] = d[k * size + i] = dk;
    }
    members[i] = weightI + weightJ;
    height[i] = joinedHeight;
    node[i] = joined;
    active.splice(bestB, 1);
  }
  return { root: node[active[0]], rooted: true };
}

/** A tree of no rows cannot be; of one row it is that row; of two, the two half a distance from where they meet. */
function smallTree(d: Float64Array, size: number, rooted: boolean): BuiltTree {
  assertTruthy(size > 0, 'A tree needs at least one row.');
  if (size === 1) return { root: { id: 0, children: [] }, rooted };
  const half = d[1] / 2;
  const leaves: TreeNode[] = [
    { id: 0, length: half, children: [] },
    { id: 1, length: half, children: [] },
  ];
  return { root: { id: 2, children: leaves }, rooted };
}

/**
 * Largest distance a tree is built from. Far beyond any distance between sequences, and far enough
 * below the largest number there is that sums of a few of them stay finite.
 */
export const MAX_TREE_DISTANCE = 1e100;

/**
 * A copy of the matrix to work on, after checking that it is one a tree can be built from. The copy
 * is what is checked: whatever the caller's array answers the second time it is read, the numbers
 * the tree is built from are the numbers that passed.
 */
function checkedCopy(distances: DistanceMatrix): { size: number; d: Float64Array } {
  const { size, values } = distances;
  assertTruthy(Number.isInteger(size) && size >= 0, `Not a number of rows: ${size}.`);
  assertTruthy(
    values.length === size * size,
    `A matrix of ${size} rows has ${size * size} cells, not ${values.length}.`,
  );
  const d = Float64Array.from({ length: size * size }, (_, index) => values[index]);
  for (let i = 0; i < size; i++) {
    assertTruthy(d[i * size + i] === 0, `The distance of row ${i} to itself is not zero.`);
    for (let j = i + 1; j < size; j++) {
      const distance = d[i * size + j];
      assertTruthy(
        distance >= 0 && distance <= MAX_TREE_DISTANCE,
        `Rows ${i} and ${j}: not a distance a tree can be built from: ${distance}.`,
      );
      assertTruthy(distance === d[j * size + i], `Rows ${i} and ${j}: the matrix is not symmetric.`);
    }
  }
  return { size, d };
}
