/**
 * A phylogenetic tree as the tree readers of `@fishka/seqio` return it. The two packages do not
 * depend on each other: the types only have the same shape.
 */
export interface TreeNodeInput {
  /** Label as written: a taxon on a leaf; a clade name or a support value on an internal node. */
  readonly name?: string;
  /** Length of the branch leading to this node from its parent. */
  readonly length?: number;
  /** Comments attached to the node itself. */
  readonly comments?: readonly string[];
  /** Comments attached to the branch above the node. */
  readonly branchComments?: readonly string[];
  readonly children: readonly TreeNodeInput[];
}

/**
 * A tree node with an identity. The `id` is unique within its tree and is what every operation keeps:
 * a node that survives an operation has the same id in the result, whatever happened to the object.
 *
 * Trees are IMMUTABLE. An operation never changes its input; it returns a new root that shares the
 * untouched subtrees with the old one by reference, and returns the very same root when there is
 * nothing to change.
 *
 * An id names a vertex, not a clade: after rerooting the same vertex may have the other side of the
 * tree below it.
 */
export interface TreeNode extends TreeNodeInput {
  readonly id: number;
  readonly children: readonly TreeNode[];
}
