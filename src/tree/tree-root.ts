import { assertTruthy } from '@fishka/assertions';
import { addLengths, indexTree, makeNode, positionOfId, TreeIndex } from './tree-node';
import { TreeNode } from './types';

/** How rerooting treats what the tree carries. */
export interface RerootLabelOptions {
  /**
   * Whether an internal label that reads as a number (`95`, `0.98`, `95.2/100`) is a support value —
   * true by default. A support value describes the split its branch makes, so it travels with the
   * branch when the branch changes direction; any other label is the name of its node and stays.
   * Pass false for a tree whose internal nodes are numbered rather than scored.
   */
  supportLabels?: boolean;
}

export interface RerootOptions extends RerootLabelOptions {
  /**
   * Where on the branch the root goes, as a share of its length: 0 at the node, 1 at the far end,
   * 0.5 — the middle — by default. A share rather than a distance, so that it also says something
   * on a branch with no length.
   */
  position?: number;
  /** Id for the root node when one has to be made; one more than the largest id of the tree by default. */
  rootId?: number;
}

/** A number, or several joined with `/` as IQ-TREE writes two kinds of support at once. */
const SUPPORT_LABEL = /^(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?(\/(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?)*$/;

/**
 * Tells whether a label reads as a support value: a number (`95`, `0.98`, `1e-3`), or several joined
 * with `/` (`95.2/100`). It is how rerooting tells a support value from a name (see
 * {@link RerootLabelOptions}); a viewer that draws the two differently should ask the same question.
 */
export function isSupportLabel(label: string): boolean {
  return SUPPORT_LABEL.test(label);
}

/** What belongs to the branch above a node rather than to the node. */
interface BranchData {
  length?: number;
  branchComments?: readonly string[];
  support?: string;
}

/**
 * Roots the tree on the branch above the node with the id.
 *
 * A new root node is put on that branch, with the node on one side and the rest of the tree on the
 * other. The branches between the old root and the new one change direction, and what belongs to a
 * branch goes with it: its length, its `branchComments`, and a support label (see
 * {@link RerootLabelOptions}). What belongs to a node — its `comments`, a label that is a name —
 * stays on the node. The branch the root lands on is cut in two; its comments and support stay on the
 * half that leads to the node, so that nothing is counted twice.
 *
 * The old root is left with one child fewer:
 * - with two or more it stays, an ordinary node now;
 * - with one, it is taken out and its two branches become one (lengths add up; the child keeps its
 *   own comments and label and takes the other branch's only where it has none) — unless it has a
 *   name or comments, in which case it stays, with its single child, rather than lose them;
 * - with none (a root that was a mere stem) it is dropped, and so is the old stem above the topmost
 *   node that branches. A stem never turns into a leaf.
 * The length and the branch comments of the old root itself — a stem leading nowhere — are dropped.
 *
 * When the node is a child of a root with two children, the root is already on that branch: the
 * branch is the whole stretch between the node and its sibling, `position` is measured along all of
 * it, and the root node is kept — only the two lengths change.
 *
 * A node has one label. Where a support value arrives at a node that keeps a name of its own, the name
 * stays and the support value is dropped.
 *
 * Returns the tree as it is when the node is the root, or when nothing lies on the other side of the
 * branch.
 */
export function rerootTree(root: TreeNode, id: number, options: RerootOptions = {}): TreeNode {
  const { position = 0.5 } = options;
  assertTruthy(position >= 0 && position <= 1, `Root position must be a number from 0 to 1, got ${position}.`);
  const index = indexTree(root);
  return rootOnBranch(root, index, positionOfId(index, id), branch => position * branch, options);
}

/**
 * Makes the node with the id the root, without adding a node: what used to be above it becomes one
 * more child, the last. Branch data moves and the old root is treated as in {@link rerootTree}; the
 * node's own branch — length, branch comments, support — goes to that new child.
 *
 * The node must not be a leaf: as a root it would stop being one. Returns the tree as it is when the
 * node is the root already.
 */
export function rerootTreeAtNode(root: TreeNode, id: number, options: RerootLabelOptions = {}): TreeNode {
  const { supportLabels = true } = options;
  const index = indexTree(root);
  const at = positionOfId(index, id);
  if (index.parents[at] < 0) return root;
  const node = index.nodes[at];
  assertTruthy(node.children.length > 0, 'A leaf cannot be made the root: root on the branch above it instead.');
  const far = reverseAbove(index, at, branchDataOf(node, supportLabels), supportLabels);
  const children = far === undefined ? node.children : [...node.children, far];
  return makeNode({ id: node.id, name: ownNameOf(node, supportLabels), comments: node.comments, children });
}

/**
 * Roots the tree at the middle of the longest path between two of its leaves.
 *
 * Lengths are taken as the tree has them — negative ones too, as neighbor joining leaves them — and a
 * missing length counts as zero. So the root ends up at equal distance, as the lengths add up, from
 * the two ends of the path. A tree with no lengths between its leaves is measured in branches, each
 * counting as one. A branch there is what
 * runs between two nodes that fork or end: a node with a single child is a point on a branch, and so
 * is a root with two children — otherwise putting a root on a branch would lengthen the very path it
 * halves. Lengths above the topmost fork — the root's own, a stem's — are on no path and are ignored. Of several longest paths
 * the first in the order of the tree is taken, so reordering a tree with ties may move the root.
 *
 * When the middle falls on a node, that node becomes the root ({@link rerootTreeAtNode}); otherwise a
 * root is put on the branch ({@link rerootTree}). Returns the tree as it is when it is rooted there
 * already — single-child nodes above that point do not count — has fewer than two leaves, or has no
 * path longer than zero: with negative lengths a longest path may add up to nothing or less, and
 * there is no sensible middle to it.
 */
export function midpointRootTree(root: TreeNode, options: RerootLabelOptions & { rootId?: number } = {}): TreeNode {
  const index = indexTree(root);
  const { nodes, parents } = index;
  const count = nodes.length;
  // The node the tree really starts from: below any single-child nodes at the top. In preorder
  // everything after it is below it.
  let start = 0;
  while (nodes[start].children.length === 1) start++;
  let measured = false;
  for (let i = start + 1; i < count && !measured; i++) measured = nodes[i].length !== undefined;
  const spans = new Float64Array(count);
  if (measured) {
    for (let i = start + 1; i < count; i++) spans[i] = nodes[i].length ?? 0;
  } else {
    const startIsOnBranch = nodes[start].children.length === 2;
    for (let i = start + 1; i < count; i++) {
      const parent = parents[i];
      if (nodes[parent].children.length === 1) spans[i] = 0;
      else spans[i] = parent === start && startIsOnBranch ? 0.5 : 1;
    }
  }

  // For every node, the two children through which the farthest leaves are reached, and how far.
  const first = new Int32Array(count).fill(-1);
  const second = new Int32Array(count).fill(-1);
  const firstReach = new Float64Array(count);
  const secondReach = new Float64Array(count);
  for (let i = count - 1; i >= 1; i--) {
    const parent = parents[i];
    const reach = spans[i] + firstReach[i];
    // Children come right to left, so `>=` lets the leftmost of equals win.
    if (first[parent] < 0 || reach >= firstReach[parent]) {
      second[parent] = first[parent];
      secondReach[parent] = firstReach[parent];
      first[parent] = i;
      firstReach[parent] = reach;
    } else if (second[parent] < 0 || reach >= secondReach[parent]) {
      second[parent] = i;
      secondReach[parent] = reach;
    }
  }
  let top = -1;
  let longest = 0;
  for (let i = 0; i < count; i++) {
    if (second[i] >= 0 && firstReach[i] + secondReach[i] > longest) {
      top = i;
      longest = firstReach[i] + secondReach[i];
    }
  }
  if (top < 0) return root;
  assertTruthy(Number.isFinite(longest), 'The branch lengths of the tree are too large to add up.');

  // Sums of the same lengths taken in different orders differ in the last bits; without a tolerance
  // a tree rooted at its midpoint would be "moved" by 1e-17 every time.
  const tolerance = longest * 1e-12;
  // The middle is where the far end of the longer arm is half the path away. Each step compares that
  // half with how far the arm still reaches — reaches kept as they were added up, never a running
  // difference, which loses everything when two arms nearly cancel out.
  const half = longest / 2;
  // The smallest number there is has no half: such a path cannot be told from no path.
  if (half === 0) return root;
  let current = top;
  for (;;) {
    let child = first[current];
    if (Math.abs(firstReach[current] - half) <= tolerance) {
      // On a node. A single-child node at no distance at all from its child is the same point: take
      // the lowest such node, the one that forks.
      while (nodes[current].children.length === 1 && spans[child] === 0) {
        current = child;
        child = first[current];
      }
      // Only single-child nodes above: the tree starts from this node as it is.
      return hasOnlyStemAbove(index, current) ? root : rerootTreeAtNode(root, nodes[current].id, options);
    }
    assertTruthy(child >= 0, 'The middle of the longest path was not found on it.');
    const below = firstReach[child];
    if (half > below + tolerance) {
      // Inside the branch above `child`, this far from it. Said as a distance and not as a share:
      // under a two-child root the branch runs on to the sibling, whose length may be negative.
      const near = half - below;
      return rootOnBranch(root, index, child, () => near, options);
    }
    current = child;
  }
}

/**
 * Puts the root on the branch above the node at the position. See {@link rerootTree}.
 * @param nearOf Given the length of the branch, returns how far from the node the root goes. Not
 *   called for a branch with no length.
 */
function rootOnBranch(
  root: TreeNode,
  index: TreeIndex,
  at: number,
  nearOf: (branch: number) => number,
  options: RerootLabelOptions & { rootId?: number },
): TreeNode {
  const parentAt = index.parents[at];
  if (parentAt < 0) return root;
  const node = index.nodes[at];
  const parent = index.nodes[parentAt];

  if (parentAt === 0 && parent.children.length === 2) {
    const sibling = parent.children[0] === node ? parent.children[1] : parent.children[0];
    const total = addLengths(node.length, sibling.length);
    // With no lengths there is nowhere to move along the branch.
    if (total === undefined) return root;
    const near = nearOf(total);
    // What is left of the whole branch — unless the two lengths are too large to add up while what is
    // left of each is not. Taking the rest of one length first would, in turn, lose small differences.
    const far = Number.isFinite(total) ? total - near : (sibling.length ?? 0) + ((node.length ?? 0) - near);
    assertTruthy(
      Number.isFinite(near) && Number.isFinite(far),
      'The branch lengths of the tree are too large to add up.',
    );
    if (near === node.length && far === sibling.length) return root;
    const children = parent.children.map(child => makeNode({ ...child, length: child === node ? near : far }));
    return makeNode({ ...parent, children });
  }

  const { length } = node;
  const near = length === undefined ? undefined : nearOf(length);
  const farLength = length === undefined || near === undefined ? undefined : length - near;
  const far = reverseAbove(index, at, { length: farLength }, options.supportLabels ?? true);
  if (far === undefined) return root;
  const nearNode = near === length ? node : makeNode({ ...node, length: near });
  return makeNode({ id: newRootId(index, options.rootId), children: [nearNode, far] });
}

/** Returns the id for a root node that is being made, refusing one that would not be unique. */
function newRootId(index: TreeIndex, requested: number | undefined): number {
  const id = requested ?? index.maxId + 1;
  assertTruthy(Number.isSafeInteger(id), `A node id must be a safe integer, got ${id}.`);
  assertTruthy(
    requested === undefined || index.nodes.every(node => node.id !== id),
    `The tree already has a node with the id ${id}.`,
  );
  return id;
}

/** Tells whether every node above the one at the position has a single child — or there is none. */
function hasOnlyStemAbove(index: TreeIndex, position: number): boolean {
  for (let at = index.parents[position]; at >= 0; at = index.parents[at]) {
    if (index.nodes[at].children.length !== 1) return false;
  }
  return true;
}

/**
 * Builds what hangs on the far side of the branch above the node at `start`: its former parent with
 * that branch reversed, the grandparent below the parent, and so on up to the old root.
 * @param incoming What the branch from the new root down to the former parent carries.
 * @returns The former parent as it is in the rerooted tree — or whatever took its place — or
 *   undefined when nothing is left on that side.
 */
function reverseAbove(
  index: TreeIndex,
  start: number,
  incoming: BranchData,
  supportLabels: boolean,
): TreeNode | undefined {
  const { nodes, parents } = index;
  // The ancestors of the start node, nearest first, and for each the child that leads back to it.
  const path: number[] = [];
  const pathChildren: number[] = [];
  for (let below = start, at = parents[start]; at >= 0; below = at, at = parents[at]) {
    path.push(at);
    pathChildren.push(below);
  }
  // Built from the old root down, so that each node finds its former parent ready.
  let reversed: TreeNode | undefined;
  for (let i = path.length - 1; i >= 0; i--) {
    const node = nodes[path[i]];
    const pathChild = nodes[pathChildren[i]];
    // The former parent takes the place of the child the path came through.
    const children: TreeNode[] = [];
    for (const child of node.children) {
      if (child !== pathChild) children.push(child);
      else if (reversed !== undefined) children.push(reversed);
    }
    if (children.length === 0) {
      reversed = undefined;
      continue;
    }
    const branch = i === 0 ? incoming : branchDataOf(pathChild, supportLabels);
    const name = ownNameOf(node, supportLabels);
    const hasOwnData = name !== undefined || (node.comments !== undefined && node.comments.length > 0);
    // Two children before, one now: the node has become a mere bend in a branch.
    if (children.length === 1 && node.children.length === 2 && !hasOwnData) {
      reversed = joinBranch(branch, children[0]);
    } else {
      reversed = makeNode({
        id: node.id,
        name: name ?? branch.support,
        length: branch.length,
        comments: node.comments,
        branchComments: branch.branchComments,
        children,
      });
    }
  }
  return reversed;
}

/** Joins a branch with the branch below it, above `child`: one branch now, and `child` carries it. */
function joinBranch(upper: BranchData, child: TreeNode): TreeNode {
  const hasBranchComments = child.branchComments !== undefined && child.branchComments.length > 0;
  return makeNode({
    ...child,
    // Support is a property of internal branches: it must not turn into the name of a leaf.
    name: child.name ?? (child.children.length > 0 ? upper.support : undefined),
    length: addLengths(upper.length, child.length),
    branchComments: hasBranchComments ? child.branchComments : upper.branchComments,
  });
}

function branchDataOf(node: TreeNode, supportLabels: boolean): BranchData {
  return { length: node.length, branchComments: node.branchComments, support: supportOf(node, supportLabels) };
}

/** Returns the label of the node when it is a support value. Leaves have none: their label is a taxon. */
function supportOf(node: TreeNode, supportLabels: boolean): string | undefined {
  const { name } = node;
  return supportLabels && name !== undefined && node.children.length > 0 && SUPPORT_LABEL.test(name) ? name : undefined;
}

/** Returns the label of the node when it is its name, which stays with it. */
function ownNameOf(node: TreeNode, supportLabels: boolean): string | undefined {
  return supportOf(node, supportLabels) === undefined ? node.name : undefined;
}
