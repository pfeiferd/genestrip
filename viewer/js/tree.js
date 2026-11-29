/* Software: genestrip, License: Apache 2.0 subject to “Commons Clause” License Condition v1.0, Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de) */
// Builds the taxonomy of a CSV file from its columns "taxid" and "parent taxid". Files without "parent
// taxid" are in tree order (pre-order), so there the parent of a row is the last row before it with a
// lower "level".

var GSV = typeof GSV === "undefined" ? {} : GSV;

GSV.tree = (function() {
	function columnIndex(columns, name) {
		for (var i = 0; i < columns.length; i++) {
			if (columns[i].name === name) {
				return i;
			}
		}
		return -1;
	}

	/**
	 * Whether the row is the TOTAL row, which is no tax id: match files leave its tax id empty, dbinfo
	 * files put the database's MD5 sum there.
	 */
	function isTotal(columns, row) {
		var taxidCol = columnIndex(columns, "taxid");
		if (taxidCol >= 0 && row.values[taxidCol] === null) {
			return true;
		}
		var nameCol = columnIndex(columns, "name");
		return row.index === 0 && nameCol >= 0 && row.values[nameCol] === "TOTAL";
	}

	/**
	 * Returns {roots, extras, nodes}: roots are the nodes without a parent in the file, extras the rows
	 * that are not tax ids (the TOTAL row), nodes all tree nodes in file order. A node is {row, parent,
	 * children, depth}. Returns null if the file has neither "taxid" nor "level".
	 */
	function build(data) {
		var taxidCol = columnIndex(data.columns, "taxid");
		var parentCol = columnIndex(data.columns, "parent taxid");
		var levelCol = columnIndex(data.columns, "level");
		if (taxidCol < 0 && levelCol < 0) {
			return null;
		}
		var nodes = [];
		var extras = [];
		var byTaxid = {};
		data.rows.forEach(function(row) {
			if (isTotal(data.columns, row)) {
				extras.push(row);
				return;
			}
			var taxid = taxidCol >= 0 ? row.values[taxidCol] : null;
			var node = { row: row, parent: null, children: [], depth: 0 };
			nodes.push(node);
			if (taxid !== null) {
				byTaxid[String(taxid)] = node;
			}
		});
		if (parentCol >= 0 && taxidCol >= 0) {
			nodes.forEach(function(node) {
				var p = node.row.values[parentCol];
				var parent = p === null ? null : byTaxid[String(p)];
				if (parent && parent !== node) {
					node.parent = parent;
				}
			});
		} else {
			var stack = [];
			nodes.forEach(function(node) {
				var level = node.row.values[levelCol];
				while (stack.length > 0 && stack[stack.length - 1].row.values[levelCol] >= level) {
					stack.pop();
				}
				node.parent = stack.length > 0 ? stack[stack.length - 1] : null;
				stack.push(node);
			});
		}
		// A cycle in the parent ids would hide its nodes; such a node becomes a root. Each node is
		// visited once: mark 1 while on the current path up, 2 once known to reach a root.
		nodes.forEach(function(node) {
			var path = [];
			var n = node;
			while (n && n.mark !== 2) {
				if (n.mark === 1) {
					n.parent = null;
					break;
				}
				n.mark = 1;
				path.push(n);
				n = n.parent;
			}
			path.forEach(function(p) { p.mark = 2; });
		});
		nodes.forEach(function(node) { delete node.mark; });
		var roots = [];
		nodes.forEach(function(node) {
			if (node.parent) {
				node.parent.children.push(node);
			} else {
				roots.push(node);
			}
		});
		function setDepth(list, depth) {
			list.forEach(function(node) {
				node.depth = depth;
				setDepth(node.children, depth + 1);
			});
		}
		setDepth(roots, 0);
		return { roots: roots, extras: extras, nodes: nodes };
	}

	/**
	 * Sets node.agg to the largest (or, with useMin, the smallest) value of the column in the node's
	 * subtree, the node included; null if the subtree has no value.
	 */
	function aggregate(tree, column, useMin) {
		function walk(node) {
			var agg = node.row.values[column];
			if (agg !== null && !isFinite(agg)) {
				agg = null;
			}
			node.children.forEach(function(child) {
				var v = walk(child);
				if (v !== null && (agg === null || (useMin ? v < agg : v > agg))) {
					agg = v;
				}
			});
			node.agg = agg;
			return agg;
		}
		tree.roots.forEach(walk);
	}

	/** Sorts the children of every node (and the roots) with the given node comparator. */
	function sort(tree, comparator) {
		function sortList(list) {
			list.sort(comparator);
			list.forEach(function(node) { sortList(node.children); });
		}
		sortList(tree.roots);
	}

	/**
	 * Returns the nodes to show, in display order: the children of a node are shown if it is expanded.
	 * With a filter (a function on rows), only nodes are shown that match or have a matching descendant;
	 * the latter are marked with node.below before isExpanded is asked for them, so that it can open them.
	 */
	function visible(tree, isExpanded, matches) {
		var result = [];
		function hasMatch(node) {
			if (node.match === undefined) {
				node.match = matches(node.row);
				node.below = false;
				node.children.forEach(function(child) {
					if (hasMatch(child)) {
						node.below = true;
					}
				});
			}
			return node.match || node.below;
		}
		function walk(list) {
			list.forEach(function(node) {
				if (matches) {
					if (!hasMatch(node)) {
						return;
					}
					result.push(node);
					if (isExpanded(node)) {
						walk(node.children);
					}
				} else {
					result.push(node);
					if (isExpanded(node)) {
						walk(node.children);
					}
				}
			});
		}
		if (matches) {
			tree.nodes.forEach(function(node) { delete node.match; delete node.below; });
		}
		walk(tree.roots);
		return result;
	}

	return { build: build, isTotal: isTotal, aggregate: aggregate, sort: sort, visible: visible, columnIndex: columnIndex };
})();
