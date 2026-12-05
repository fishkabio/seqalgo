import { assertTruthy } from '@fishka/assertions';
import { indexTree, NodeFields } from './tree-node';
import { TreeNode, TreeNodeInput } from './types';

/**
 * Copies a tree, giving every node an id: `firstId` for the root and on in preorder (a parent before
 * its children, children left to right). Nothing of the input is shared with the copy.
 */
export function numberTree(input: TreeNodeInput, firstId = 0): TreeNode {
  assertTruthy(Number.isSafeInteger(firstId), `A node id must be a safe integer, got ${firstId}.`);
  let nextId = firstId;
  const copy = (source: TreeNodeInput): NodeFields & { children: TreeNode[] } => {
    // Past the safe integers adding one no longer gives a new number, and ids would repeat.
    assertTruthy(Number.isSafeInteger(nextId), `Node ids starting from ${firstId} run out of safe integers.`);
    const node: NodeFields & { children: TreeNode[] } = { id: nextId++, children: [] };
    if (source.name !== undefined) node.name = source.name;
    if (source.length !== undefined) node.length = source.length;
    if (source.comments !== undefined) node.comments = [...source.comments];
    if (source.branchComments !== undefined) node.branchComments = [...source.branchComments];
    return node;
  };
  const root = copy(input);
  // Each pending source node comes with the children array its copy goes into.
  const pending: TreeNodeInput[] = [];
  const pendingTargets: TreeNode[][] = [];
  const pushChildren = (source: TreeNodeInput, target: TreeNode[]): void => {
    for (let i = source.children.length - 1; i >= 0; i--) {
      pending.push(source.children[i]);
      pendingTargets.push(target);
    }
  };
  pushChildren(input, root.children);
  for (let source = pending.pop(); source !== undefined; source = pending.pop()) {
    const node = copy(source);
    pendingTargets.pop()?.push(node);
    pushChildren(source, node.children);
  }
  return root;
}

/** Returns the nodes of the tree in preorder: a parent before its children, children left to right. */
export function treeNodes(root: TreeNode): TreeNode[] {
  return [...indexTree(root).nodes];
}

/** Returns the leaves of the tree in the order they are drawn: left to right, top to bottom. */
export function treeLeaves(root: TreeNode): TreeNode[] {
  return indexTree(root).nodes.filter(node => node.children.length === 0);
}
