/** Helpers shared by the tree operations. Internal: not re-exported from the package. */

import { assertTruthy } from '@fishka/assertions';
import { TreeNode } from './types';

/** The fields of a node while it is being put together. */
export interface NodeFields {
  id: number;
  name?: string;
  length?: number;
  comments?: readonly string[];
  branchComments?: readonly string[];
  children: readonly TreeNode[];
}

/** Builds a node, leaving out the fields that have no value so that equal trees are equal objects. */
export function makeNode(fields: NodeFields): TreeNode {
  const { id, name, length, comments, branchComments, children } = fields;
  const node: NodeFields = { id, children };
  if (name !== undefined) node.name = name;
  if (length !== undefined) node.length = length;
  if (comments !== undefined) node.comments = comments;
  if (branchComments !== undefined) node.branchComments = branchComments;
  return node;
}

/**
 * Adds two branch lengths that become one branch. A missing length counts as zero next to a known
 * one; two missing lengths stay missing.
 */
export function addLengths(a: number | undefined, b: number | undefined): number | undefined {
  return a === undefined && b === undefined ? undefined : (a ?? 0) + (b ?? 0);
}

/** A tree laid out for random access: its nodes in preorder and the parent of each. */
export interface TreeIndex {
  /** Parent before child, children left to right. */
  readonly nodes: readonly TreeNode[];
  /** Position in `nodes` of the parent of the node at the same position; -1 for the root. */
  readonly parents: Int32Array;
  /** Largest id in the tree. */
  readonly maxId: number;
}

/** Walks the tree once, without recursion: a tree may be deeper than the call stack. */
export function indexTree(root: TreeNode): TreeIndex {
  const nodes: TreeNode[] = [];
  const parentList: number[] = [];
  const pending: TreeNode[] = [root];
  const pendingParents: number[] = [-1];
  let maxId = root.id;
  for (let node = pending.pop(); node !== undefined; node = pending.pop()) {
    const position = nodes.length;
    nodes.push(node);
    parentList.push(pendingParents.pop() ?? -1);
    if (node.id > maxId) maxId = node.id;
    const { children } = node;
    for (let i = children.length - 1; i >= 0; i--) {
      pending.push(children[i]);
      pendingParents.push(position);
    }
  }
  return { nodes, parents: Int32Array.from(parentList), maxId };
}

/** Returns the position of the node with the id, failing when the tree has none or several. */
export function positionOfId(index: TreeIndex, id: number): number {
  let found = -1;
  for (let i = 0; i < index.nodes.length; i++) {
    if (index.nodes[i].id !== id) continue;
    assertTruthy(found < 0, `The tree has several nodes with the id ${id}.`);
    found = i;
  }
  assertTruthy(found >= 0, `The tree has no node with the id ${id}.`);
  return found;
}

/**
 * Returns the root of the tree in which `replacement` stands where the node at `position` stood: the
 * ancestors of that node are rebuilt, everything else is shared.
 */
export function replaceNode(index: TreeIndex, position: number, replacement: TreeNode): TreeNode {
  let current = replacement;
  let at = position;
  for (let parentAt = index.parents[at]; parentAt >= 0; parentAt = index.parents[at]) {
    const parent = index.nodes[parentAt];
    const old = index.nodes[at];
    const built = current;
    current = makeNode({ ...parent, children: parent.children.map(child => (child === old ? built : child)) });
    at = parentAt;
  }
  return current;
}
