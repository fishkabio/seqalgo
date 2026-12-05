import { indexTree, makeNode, positionOfId, replaceNode } from './tree-node';
import { TreeNode } from './types';

/**
 * Orders the children of every node by the number of leaves below them: the smallest clade first
 * ('ascending') or last ('descending'). Clades of the same size keep their order.
 */
export function ladderizeTree(root: TreeNode, order: 'ascending' | 'descending' = 'ascending'): TreeNode {
  const { nodes, parents } = indexTree(root);
  const sign = order === 'ascending' ? 1 : -1;
  const leafCounts = new Int32Array(nodes.length);
  const rebuilt: TreeNode[] = new Array<TreeNode>(nodes.length);
  // Positions of the children of each node, filled as the nodes are met in reverse preorder — that is,
  // right to left — so each list ends up reversed.
  const childPositions: number[][] = nodes.map(() => []);
  for (let position = nodes.length - 1; position >= 0; position--) {
    const node = nodes[position];
    const ofChildren = childPositions[position].reverse();
    if (ofChildren.length === 0) {
      leafCounts[position] = 1;
      rebuilt[position] = node;
    } else {
      let leaves = 0;
      for (const childPosition of ofChildren) leaves += leafCounts[childPosition];
      leafCounts[position] = leaves;
      // Positions grow left to right, so comparing them keeps the order of equal clades.
      const sorted = [...ofChildren].sort((a, b) => sign * (leafCounts[a] - leafCounts[b]) || a - b);
      const children = sorted.map(childPosition => rebuilt[childPosition]);
      const same = children.every((child, i) => child === node.children[i]);
      rebuilt[position] = same ? node : makeNode({ ...node, children });
    }
    const parent = parents[position];
    if (parent >= 0) childPositions[parent].push(position);
  }
  return rebuilt[0];
}

/** Reverses the order of the children of the node with the id — for two children, swaps them. */
export function rotateTreeNode(root: TreeNode, id: number): TreeNode {
  const index = indexTree(root);
  const position = positionOfId(index, id);
  const node = index.nodes[position];
  if (node.children.length < 2) return root;
  return replaceNode(index, position, makeNode({ ...node, children: [...node.children].reverse() }));
}
