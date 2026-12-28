/* Software: genestrip, module viewer. Public domain: CC0 1.0 Universal, see LICENSE.txt. */
// The viewer: a local CSV file of match or ftmatch as a table or as a tree table along the taxonomy,
// with search as you type, sorting, moving, showing and hiding of columns and coloring by a column.

var GSV = typeof GSV === "undefined" ? {} : GSV;

GSV.viewer = (function() {
	// More rows than this are only shown on request, to keep the page responsive.
	var MAX_ROWS = 2000;
	// The columns shown when there are no settings yet; all others are hidden.
	var DEFAULT_COLUMNS = ["pos", "name", "rank", "taxid", "reads", "acc. reads", "kmers from reads", "kmers",
		"unique kmers", "max contig length", "avg. read length", "db coverage", "unique kmers / exp.", "db kmers",
		"mean error", "shared fraction", "shared fraction low", "shared fraction high", "evo distance", "evo distance low", "evo distance high",
		// dbinfo files
		"stored kmers", "requested", "distance", "distance portion",
		// the fit of the branch lengths
		"chain", "branch length", "depth", "pairs", "rms residual",
		// gdmatch
		"genome distribution", "genome shared fraction", "genome evo distance", "genome evo distance low",
		"genome evo distance high",
		// gdmatch with the topic model (gd.topics)
		"topic weight", "topic weight low", "topic weight high", "topic abundance", "topic abundance low",
		"topic abundance high", "topic fit p-value", "topic error share"];
	var INDENT = 16;
	// The least a node is indented beyond its parent where the indentation follows a column: without it,
	// nodes the column says nothing about - those above the root of a fit, which has no branch length -
	// would all fall to the left edge and the nesting there would be invisible.
	var MIN_INDENT = 4;

	var state = {
		lan: "en",
		view: "table",
		sort: null,
		order: null,
		hidden: {},
		colorBy: "",
		log: false,
		subtree: true,
		indentBy: "level",
		minIndent: true,
		subsearch: true,
		// Whether the nodes of the tree are open unless opened or closed one by one.
		expanded: true,
		// The search applies to all tabs, like the other controls.
		search: "",
		// The parts the histograms are shown in, 0 for as they are.
		histoBins: 0,
		dark: false
	};
	// The open files, one per tab. The fields of the current tab are held in the variables below while
	// it is shown; the settings (columns, sorting, view, coloring) are common to all tabs.
	var tabs = [];
	var current = -1;
	var dragTab = null;
	// The title of the page as given in its HTML; the shown file is put in front of it.
	var baseTitle = "Genestrip Viewer";
	var data = null;
	var tree = null;
	var treeSortKey = null;
	var fileName = null;
	var showAll = false;
	var storedIn = null;
	var dragColumn = null;

	function $(id) {
		return document.getElementById(id);
	}

	function t(key) {
		var value = GSV.i18n[state.lan][key];
		return value === undefined ? key : value;
	}

	function esc(s) {
		return String(s).replace(/&/g, "&amp;").replace(/"/g, "&quot;").replace(/'/g, "&#39;")
			.replace(/</g, "&lt;").replace(/>/g, "&gt;");
	}

	/* Settings */

	function loadSettings() {
		var s = GSV.settings.load();
		var browserLan = (navigator.language || "").toLowerCase().indexOf("de") === 0 ? "de" : "en";
		state.lan = s.lan === "de" || s.lan === "en" ? s.lan : browserLan;
		state.view = s.view === "tree" ? "tree" : "table";
		state.sort = s.sort && typeof s.sort.name === "string" ? { name: s.sort.name, asc: !!s.sort.asc } : null;
		state.order = typeof s.order === "string" && s.order !== "" ? s.order.split("|") : null;
		state.hidden = {};
		if (typeof s.hidden === "string" && s.hidden !== "") {
			s.hidden.split("|").forEach(function(name) { state.hidden[name] = true; });
		}
		state.colorBy = typeof s.colorBy === "string" ? s.colorBy : "";
		state.log = !!s.log;
		state.subtree = s.subtree !== false;
		state.indentBy = INDENT_MODES.hasOwnProperty(s.indentBy) ? s.indentBy : "level";
		state.minIndent = s.minIndent !== false;
		state.subsearch = s.subsearch !== false;
		state.expanded = s.expanded !== false;
		state.search = typeof s.search === "string" ? s.search : "";
		state.histoBins = typeof s.histoBins === "number" && s.histoBins >= 0 ? s.histoBins : 0;
		state.dark = isDark(s);
	}

	// Without a setting, the night mode follows the system.
	function isDark(s) {
		return typeof s.dark === "boolean" ? s.dark
			: !!(window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches);
	}

	function saveSettings() {
		var hidden = Object.keys(state.hidden).filter(function(name) { return state.hidden[name]; });
		storedIn = GSV.settings.save({
			lan: state.lan,
			view: state.view,
			sort: state.sort,
			order: state.order ? state.order.join("|") : "",
			hidden: hidden.join("|"),
			colorBy: state.colorBy,
			log: state.log,
			subtree: state.subtree,
			indentBy: state.indentBy,
			minIndent: state.minIndent,
			subsearch: state.subsearch,
			expanded: state.expanded,
			search: state.search,
			histoBins: state.histoBins,
			dark: state.dark
		});
		$("resetsettings").title = t("resetsettings") + " (" + t(storedIn === "cookie" ? "storedcookie"
			: storedIn === "storage" ? "storedstorage" : "storednone") + ")";
	}

	function resetSettings() {
		GSV.settings.clear();
		var lan = state.lan;
		state.view = "table";
		state.sort = null;
		state.order = null;
		state.hidden = {};
		state.colorBy = "";
		state.log = false;
		state.subtree = true;
		state.indentBy = "level";
		state.minIndent = true;
		state.subsearch = true;
		state.expanded = true;
		state.search = "";
		$("searchfield").value = "";
		state.histoBins = 0;
		state.lan = lan;
		if (data) {
			arrangeColumns();
			buildColorOptions();
		}
		update();
	}

	/* Columns */

	function columnIndex(name) {
		return data ? GSV.tree.columnIndex(data.columns, name) : -1;
	}

	// Merges the columns of the file into the stored order. Columns met for the first time are appended,
	// shown if they are default columns. Columns of the stored order that the file lacks stay in it, so
	// that the settings survive files of other Genestrip versions.
	function arrangeColumns() {
		if (state.order === null) {
			state.order = [];
		}
		data.columns.forEach(function(c) {
			if (state.order.indexOf(c.name) < 0) {
				state.order.push(c.name);
				state.hidden[c.name] = DEFAULT_COLUMNS.indexOf(c.name) < 0;
			}
		});
	}

	function presentColumns() {
		return state.order.filter(function(name) { return columnIndex(name) >= 0; })
			.map(function(name) { return data.columns[columnIndex(name)]; });
	}

	function visibleColumns() {
		return presentColumns().filter(function(c) { return !state.hidden[c.name]; });
	}

	function moveColumn(name, beforeName) {
		var from = state.order.indexOf(name);
		if (from < 0 || name === beforeName) {
			return;
		}
		state.order.splice(from, 1);
		var to = beforeName === null ? state.order.length : state.order.indexOf(beforeName);
		state.order.splice(to < 0 ? state.order.length : to, 0, name);
	}

	/* Rows */

	// Marked once per file, in loadText.
	function isExtra(row) {
		return row.total === true;
	}

	function rowComparator() {
		var ci = state.sort ? columnIndex(state.sort.name) : -1;
		if (ci < 0) {
			return function(a, b) { return a.index - b.index; };
		}
		var asc = state.sort.asc;
		return function(a, b) {
			return GSV.csv.compare(a.values[ci], b.values[ci], asc) || a.index - b.index;
		};
	}

	// In the tree, siblings are sorted by the largest value in their subtrees (descending) or the smallest
	// (ascending), so that the branch holding the extreme value comes first; ties go by the own value.
	// Text columns and the switch turned off sort by the own value alone.
	function nodeComparator() {
		var rows = rowComparator();
		var ci = state.sort ? columnIndex(state.sort.name) : -1;
		if (!state.subtree || ci < 0 || !data.columns[ci].numeric) {
			return function(a, b) { return rows(a.row, b.row); };
		}
		var asc = state.sort.asc;
		GSV.tree.aggregate(tree, ci, asc);
		return function(a, b) {
			return GSV.csv.compare(a.agg, b.agg, asc) || rows(a.row, b.row);
		};
	}

	function searchText() {
		return state.search.trim().toLowerCase();
	}

	// The filter of the search field: the name contains the text, or the tax id equals it.
	function matcher() {
		var f = searchText();
		if (f === "") {
			return null;
		}
		var nameCol = columnIndex("name");
		var taxidCol = columnIndex("taxid");
		var matches = function(row) {
			var name = nameCol >= 0 ? row.values[nameCol] : null;
			if (name !== null && String(name).toLowerCase().indexOf(f) >= 0) {
				return true;
			}
			var taxid = taxidCol >= 0 ? row.values[taxidCol] : null;
			return taxid !== null && String(taxid) === f;
		};
		if (!state.subsearch || !tree) {
			return matches;
		}
		// With the switch, the nodes below a match are shown as well.
		var shown = {};
		function mark(list, below) {
			list.forEach(function(node) {
				var hit = below || matches(node.row);
				if (hit) {
					shown[node.row.index] = true;
				}
				mark(node.children, hit);
			});
		}
		mark(tree.roots, false);
		return function(row) {
			return shown[row.index] === true;
		};
	}

	function isTreeView() {
		return state.view === "tree" && tree !== null;
	}

	function isOpen(node) {
		return node.open !== undefined ? node.open : state.expanded;
	}

	// Shows the switch for expanding as half set when single nodes differ from it.
	function updateExpandedSwitch() {
		var box = $("expanded");
		box.checked = state.expanded;
		box.indeterminate = tree !== null && tree.nodes.some(function(node) {
			return node.open !== undefined && node.open !== state.expanded && node.children.length > 0;
		});
	}

	// While searching, nodes on the way to a match are open unless closed during this search.
	function isShownOpen(node) {
		return (node.below === true && !node.searchClosed && state.search.trim() !== "") || isOpen(node);
	}

	function clearSearchClosed() {
		if (tree) {
			tree.nodes.forEach(function(node) { delete node.searchClosed; });
		}
	}

	// The rows to show as {row, node}: the rows that are no tax ids (TOTAL) first, then the table or the tree.
	function displayRows() {
		var matches = matcher();
		var result = [];
		var extras = data.rows.filter(isExtra);
		extras.forEach(function(row) { result.push({ row: row, node: null }); });
		if (isTreeView()) {
			var key = JSON.stringify(state.sort) + state.subtree;
			if (key !== treeSortKey) {
				GSV.tree.sort(tree, nodeComparator());
				treeSortKey = key;
			}
			GSV.tree.visible(tree, isShownOpen, matches).forEach(function(node) {
				result.push({ row: node.row, node: node });
			});
		} else {
			// Sorted once per sorting and file; filtering keeps the order.
			var key = JSON.stringify(state.sort);
			if (!data.sorted || data.sortKey !== key) {
				data.sorted = data.rows.filter(function(row) { return !isExtra(row); });
				data.sorted.sort(rowComparator());
				data.sortKey = key;
			}
			data.sorted.forEach(function(row) {
				if (!matches || matches(row)) {
					result.push({ row: row, node: null });
				}
			});
		}
		return { rows: result, extras: extras.length };
	}

	/* Coloring */

	function colorScale() {
		var ci = columnIndex(state.colorBy);
		if (ci < 0 || !data.columns[ci].numeric) {
			return null;
		}
		var taxidCol = columnIndex("taxid");
		var min = null, max = null, minPositive = null;
		data.rows.forEach(function(row) {
			// The root and TOTAL would dominate the accumulated values.
			if (isExtra(row) || (taxidCol >= 0 && String(row.values[taxidCol]) === "1")) {
				return;
			}
			var v = row.values[ci];
			if (v === null || !isFinite(v)) {
				return;
			}
			min = min === null || v < min ? v : min;
			max = max === null || v > max ? v : max;
			if (v > 0) {
				minPositive = minPositive === null || v < minPositive ? v : minPositive;
			}
		});
		if (min === null) {
			return null;
		}
		var log = state.log && minPositive !== null;
		var lo = log ? Math.log(minPositive) : min;
		var hi = log ? Math.log(max) : max;
		return {
			column: ci,
			min: log ? minPositive : min,
			max: max,
			share: function(v) {
				if (v === null || !isFinite(v)) {
					return null;
				}
				if (log) {
					if (v <= 0) {
						return 0;
					}
					v = Math.log(v);
				}
				return hi > lo ? Math.min(1, Math.max(0, (v - lo) / (hi - lo))) : 1;
			}
		};
	}

	function buildColorOptions() {
		var select = $("colorby");
		var html = '<option value="">' + esc(t("nocol")) + "</option>";
		if (data) {
			data.columns.forEach(function(c) {
				if (c.numeric && !c.id) {
					html += '<option value="' + esc(c.name) + '">' + esc(c.name) + "</option>";
				}
			});
		}
		select.innerHTML = html;
		select.value = state.colorBy;
		if (select.value !== state.colorBy) {
			select.value = "";
		}
		$("logscale").checked = state.log;
		$("subtreesort").checked = state.subtree;
		updateIndentModes();
		$("minindent").checked = state.minIndent;
		$("subsearch").checked = state.subsearch;
	}

	/* Rendering */

	function highlight(text, f) {
		if (!f) {
			return esc(text);
		}
		var lower = text.toLowerCase();
		var html = "";
		var start = 0;
		for (var i = lower.indexOf(f); i >= 0; i = lower.indexOf(f, start)) {
			html += esc(text.substring(start, i)) + "<mark>" + esc(text.substring(i, i + f.length)) + "</mark>";
			start = i + f.length;
		}
		return html + esc(text.substring(start));
	}

	function renderHead(columns, colorColumn) {
		var html = "<tr>";
		columns.forEach(function(c) {
			var sorted = state.sort && state.sort.name === c.name;
			html += '<th class="sortable' + (c.index === colorColumn ? " colorcol" : "") + '" draggable="true" data-col="'
				+ esc(c.name) + '" title="' + esc(t("sorthint")) + '">' + esc(c.name) + '<span class="sorticon">'
				+ (sorted ? GSV.icon(state.sort.asc ? "up" : "down") : "") + "</span></th>";
		});
		return html + "</tr>";
	}

	// How a node may be indented: by nothing, by its level in the tree, or by a column of the file summed
	// along the path to the root. The sum is what keeps a child to the right of its parent whatever the
	// column does, and a node whose own value is empty then sits exactly where its parent sits.
	var INDENT_MODES = {
		none: { label: "indentnone", column: null },
		level: { label: "indentlevel", column: null },
		kmers: { label: "indentkmers", column: "stored kmers" },
		branch: { label: "indentbranch", column: "branch length" },
		distance: { label: "indentdistance", column: "distance portion" }
	};

	// The modes the file allows: the first two always, the others where their column is there and numeric.
	function indentModes() {
		var res = [];
		for (var key in INDENT_MODES) {
			if (INDENT_MODES.hasOwnProperty(key)) {
				var column = INDENT_MODES[key].column;
				var ci = column === null ? -1 : columnIndex(column);
				if (column === null || (ci >= 0 && data && data.columns[ci].numeric)) {
					res.push(key);
				}
			}
		}
		return res;
	}

	// Fills the list of modes with those the file allows, keeping the one chosen where it is still there.
	function updateIndentModes() {
		var modes = indentModes();
		if (modes.indexOf(state.indentBy) < 0) {
			state.indentBy = "level";
		}
		var html = "";
		modes.forEach(function(key) {
			html += '<option value="' + key + '">' + esc(t(INDENT_MODES[key].label)) + "</option>";
		});
		$("indentby").innerHTML = html;
		$("indentby").value = state.indentBy;
	}

	// The sum of a column along the path from a node to the root, empty values counting as nothing.
	function columnSum(node, column) {
		var res = 0;
		for (var n = node; n; n = n.parent) {
			var value = n.row.values[column];
			if (value !== null && value !== "") {
				res += Number(value);
			}
		}
		return res;
	}

	// How far a node is indented, in pixels.
	function indentWidth(node, indent) {
		if (indent.column < 0) {
			return indent.perLevel ? node.depth * INDENT : 0;
		}
		return node.depth * indent.minimum + columnSum(node, indent.column) * indent.scale;
	}

	// What indentWidth needs, worked out once per rendering: the column and a factor that puts the
	// farthest node where the deepest level would, so that the table keeps its width whatever is chosen.
	function indentSetting(tree) {
		var mode = INDENT_MODES[state.indentBy] || INDENT_MODES.level;
		var minimum = state.minIndent ? MIN_INDENT : 0;
		var res = { column: -1, perLevel: state.indentBy === "level", scale: 0, minimum: minimum };
		if (mode.column === null || !tree) {
			return res;
		}
		res.column = columnIndex(mode.column);
		if (res.column < 0) {
			return { column: -1, perLevel: true, scale: 0, minimum: minimum };
		}
		var maxSum = 0;
		var maxDepth = 0;
		tree.nodes.forEach(function(node) {
			if (node) {
				var sum = columnSum(node, res.column);
				if (sum > maxSum) {
					maxSum = sum;
				}
				if (node.depth > maxDepth) {
					maxDepth = node.depth;
				}
			}
		});
		// The column fills what the minimum per level leaves, so that the table keeps the width it has by
		// level whichever quantity is chosen.
		res.scale = maxSum > 0 ? maxDepth * (INDENT - minimum) / maxSum : 0;
		return res;
	}

	function renderRow(item, columns, treeColumn, scale, f, indent) {
		var row = item.row;
		var node = item.node;
		var style = "";
		if (scale && !isExtra(row)) {
			var share = scale.share(row.values[scale.column]);
			if (share !== null) {
				style = ' style="background-color: rgba(0, 132, 255, ' + (0.6 * share).toFixed(3) + ');"';
			}
		}
		var html = '<tr class="' + (isExtra(row) ? "total" : "tnormal") + '"' + style + ">";
		columns.forEach(function(c) {
			var value = row.values[c.index];
			if (c.histogram) {
				html += value === null ? "<td></td>" : '<td class="histo" data-row="' + row.index + '" data-col="' + c.index
					+ '">' + GSV.histogram.small(GSV.histogram.coarsen(value, state.histoBins)) + "</td>";
				return;
			}
			var text = GSV.csv.format(value, c);
			var title = value !== null && String(value) !== text ? ' title="' + esc(value) + '"' : "";
			html += "<td" + (c.numeric ? ' class="num"' : "") + title + ">";
			if (node && c.name === treeColumn) {
				html += '<span style="display: inline-block; width: ' + Math.round(indentWidth(node, indent))
					+ 'px;"></span>';
				if (node.children.length > 0) {
					var open = isShownOpen(node);
					html += '<span class="toggle" data-node="' + node.id + '">' + GSV.icon(open ? "down" : "right") + "</span>";
				} else {
					html += '<span class="toggle"></span>';
				}
			}
			html += (c.name === "name" ? highlight(text, f) : esc(text)) + "</td>";
		});
		return html + "</tr>";
	}

	function render() {
		updateExpandedSwitch();
		var table = $("datatable");
		if (!data) {
			table.tHead.innerHTML = "";
			table.tBodies[0].innerHTML = "";
			$("showalldiv").style.display = "none";
			$("rowinfo").textContent = "";
			showMessage(t("nofilehint"));
			return;
		}
		var columns = visibleColumns();
		var scale = colorScale();
		$("colorrange").textContent = scale ? GSV.csv.format(scale.min, data.columns[scale.column]) + " – "
			+ GSV.csv.format(scale.max, data.columns[scale.column]) : "";
		table.tHead.innerHTML = renderHead(columns, scale ? scale.column : -1);

		var shown = displayRows();
		var rows = shown.rows;
		var total = rows.length;
		if (!showAll && rows.length - shown.extras > MAX_ROWS) {
			rows = rows.slice(0, MAX_ROWS + shown.extras);
			$("showall").textContent = t("showall").replace("{n}", total - shown.extras);
			$("showalldiv").style.display = "";
		} else {
			$("showalldiv").style.display = "none";
		}
		var treeColumn = columns.some(function(c) { return c.name === "name"; }) ? "name"
			: (columns.length > 0 ? columns[0].name : null);
		var f = searchText();
		var indent = indentSetting(tree);
		var html = "";
		rows.forEach(function(item) {
			html += renderRow(item, columns, treeColumn, scale, f, indent);
		});
		table.tBodies[0].innerHTML = html;
		var dataRows = data.rows.length - shown.extras;
		$("rowinfo").textContent = dataRows + " " + t("rows") + ", " + (total - shown.extras) + " " + t("shown") + ", "
			+ t("columnsof").replace("{shown}", columns.length).replace("{all}", data.columns.length);
		showMessage(total === shown.extras && f !== "" ? t("nomatch") : null);
	}

	function showMessage(text) {
		var div = $("message");
		div.textContent = text || "";
		div.style.display = text ? "" : "none";
	}

	function updateTexts() {
		var all = document.querySelectorAll("[data-i18n]");
		for (var i = 0; i < all.length; i++) {
			all[i].textContent = t(all[i].getAttribute("data-i18n"));
		}
		all = document.querySelectorAll("[data-i18n-title]");
		for (var i = 0; i < all.length; i++) {
			all[i].title = t(all[i].getAttribute("data-i18n-title"));
		}
		["en", "de"].forEach(function(lan) {
			$(lan + "lan").className = lan === state.lan ? "selectedlan" : "lan";
		});
		document.documentElement.lang = state.lan;
		document.documentElement.classList.toggle("dark", state.dark);
		// The icon shows the mode a click switches to.
		$("nightmode").innerHTML = GSV.icon(state.dark ? "sun" : "moon", "feather");
		document.title = (fileName !== null ? fileName + " – " : "") + baseTitle;
		renderTabs();
		buildColorOptions();
	}

	/* Tabs */

	function renderTabs() {
		var html = "";
		if (tabs.length === 0) {
			html += '<div class="selectedtab">' + GSV.icon("file", "feather") + ' <span class="tabname">' + esc(t("nofile"))
				+ "</span></div>";
		}
		tabs.forEach(function(tab, i) {
			html += '<div class="' + (i === current ? "selectedtab" : "tab") + '" draggable="true" data-tab="' + i
				+ '" title="' + esc(tab.name + " (" + t("kind" + tab.data.kind) + ")") + '">' + GSV.icon("file", "feather") + ' <span class="tabname">' + esc(tab.name)
				+ '</span><span class="tabclose" data-close="' + i + '" title="' + esc(t("closetab")) + '">'
				+ GSV.icon("minus") + "</span></div>";
		});
		html += '<div class="tab" id="addtab" title="' + esc(t("open")) + '">' + GSV.icon("plus", "feather") + "</div>";
		$("tabbar").innerHTML = html;
	}

	// Keeps the state of the shown tab in it.
	function storeTab() {
		if (current >= 0) {
			var tab = tabs[current];
			tab.treeSortKey = treeSortKey;
			tab.showAll = showAll;
			tab.scrollTop = $("tablediv").scrollTop;
			tab.scrollLeft = $("tablediv").scrollLeft;
		}
	}

	function activateTab(i) {
		storeTab();
		current = i;
		var tab = i >= 0 ? tabs[i] : null;
		data = tab ? tab.data : null;
		tree = tab ? tab.tree : null;
		treeSortKey = tab ? tab.treeSortKey : null;
		fileName = tab ? tab.name : null;
		showAll = tab ? tab.showAll : false;
		showMessage(null);
		update();
		$("tablediv").scrollTop = tab ? tab.scrollTop : 0;
		$("tablediv").scrollLeft = tab ? tab.scrollLeft : 0;
		if (tab && !tree && state.view === "tree") {
			showMessage(t("notree"));
		}
	}

	function closeTab(i) {
		if (i === current) {
			tabs.splice(i, 1);
			current = -1;
			activateTab(Math.min(i, tabs.length - 1));
		} else {
			storeTab();
			tabs.splice(i, 1);
			if (i < current) {
				current--;
			}
			renderTabs();
		}
	}

	// Moves tab "from" into the gap before tab "gap"; gap = tabs.length is the end.
	function moveTab(from, gap) {
		var to = gap > from ? gap - 1 : gap;
		if (to === from) {
			return;
		}
		var shown = current >= 0 ? tabs[current] : null;
		var tab = tabs.splice(from, 1)[0];
		tabs.splice(to, 0, tab);
		current = shown ? tabs.indexOf(shown) : -1;
		renderTabs();
	}

	// The gap a tab dropped at (x, y) goes into, as {gap, after}. The tabs may wrap onto several lines:
	// the line nearest to y counts, and in it the gap before the first tab whose middle lies right of x,
	// or else the gap after its last tab (after = true).
	function tabGap(x, y) {
		var all = $("tabbar").querySelectorAll("[data-tab]");
		var lines = [];
		for (var i = 0; i < all.length; i++) {
			var rect = all[i].getBoundingClientRect();
			var line = lines.length > 0 ? lines[lines.length - 1] : null;
			// A tab starts a new line when it does not overlap the previous one vertically.
			if (line === null || rect.top >= line.bottom) {
				line = { top: rect.top, bottom: rect.bottom, tabs: [] };
				lines.push(line);
			}
			line.top = Math.min(line.top, rect.top);
			line.bottom = Math.max(line.bottom, rect.bottom);
			line.tabs.push({ index: i, middle: rect.left + rect.width / 2 });
		}
		if (lines.length === 0) {
			return { gap: 0, after: false };
		}
		var best = lines[0];
		var bestDistance = Infinity;
		lines.forEach(function(line) {
			var distance = y < line.top ? line.top - y : (y > line.bottom ? y - line.bottom : 0);
			if (distance < bestDistance) {
				best = line;
				bestDistance = distance;
			}
		});
		for (var j = 0; j < best.tabs.length; j++) {
			if (x < best.tabs[j].middle) {
				return { gap: best.tabs[j].index, after: false };
			}
		}
		return { gap: best.tabs[best.tabs.length - 1].index + 1, after: true };
	}

	// The parts on offer: the common divisors of the lengths of all histograms of the open tabs.
	function updateHistoOptions() {
		var length = 0;
		var lengths = {};
		tabs.forEach(function(tab) {
			tab.data.columns.forEach(function(c) {
				if (c.histogram && c.bins > 0) {
					length = GSV.histogram.gcd(length, c.bins);
					lengths[c.bins] = true;
				}
			});
		});
		$("histogroup").style.display = length > 0 ? "" : "none";
		if (length === 0) {
			return;
		}
		// Coarsening to the length itself only changes something if a longer histogram is open too.
		var sameLength = Object.keys(lengths).length === 1;
		var html = '<option value="0">' + esc(t("fullres")) + "</option>";
		GSV.histogram.divisors(length).forEach(function(d) {
			if (!(sameLength && d === length)) {
				html += '<option value="' + d + '">' + esc(t("parts").replace("{n}", d)) + "</option>";
			}
		});
		var select = $("histobins");
		select.innerHTML = html;
		select.value = String(state.histoBins);
		if (select.value !== String(state.histoBins)) {
			// Not on offer for the histograms open now (another length came in): shown as they are, as
			// the choice says.
			state.histoBins = 0;
			select.value = "0";
		}
	}

	function updateToolbar() {
		updateHistoOptions();
		var treeView = isTreeView();
		$("viewtable").className = "sbutton" + (treeView ? "" : " active");
		$("viewtree").className = "sbutton" + (treeView ? " active" : "");
		$("viewtree").disabled = data !== null && tree === null;
		$("treebuttons").style.display = treeView ? "" : "none";
		var disabled = data === null;
		["searchfield", "clearsearch", "colorby", "logscale", "columnsbutton", "viewtable", "expanded",
			"subtreesort", "subsearch"]
			.forEach(function(id) { $(id).disabled = disabled; });
		$("indentby").disabled = disabled;
		// Of no effect where the indentation follows no column.
		$("minindent").disabled = disabled || INDENT_MODES[state.indentBy].column === null;
		if (disabled) {
			$("viewtree").disabled = true;
		}
	}

	function update() {
		updateTexts();
		updateToolbar();
		render();
		saveSettings();
	}

	/* Loading */

	// Opens the text of a CSV file in a new tab and shows it.
	function loadText(text, name) {
		var parsed;
		try {
			parsed = GSV.csv.parse(text);
		} catch (e) {
			showMessage(name + ": " + t(e.message === "empty" || e.message === "noheader" ? e.message : "readerror"));
			return false;
		}
		parsed.rows.forEach(function(row) {
			if (GSV.tree.isTotal(parsed.columns, row)) {
				row.total = true;
			}
		});
		var newTree = GSV.tree.build(parsed);
		if (newTree) {
			newTree.nodes.forEach(function(node, i) { node.id = i; });
		}
		tabs.push({ name: name, data: parsed, tree: newTree, treeSortKey: null, showAll: false,
			scrollTop: 0, scrollLeft: 0 });
		data = parsed;
		arrangeColumns();
		activateTab(tabs.length - 1);
		return true;
	}

	// Reads the files one after the other, so that their tabs come in the order given.
	function loadFiles(files) {
		var list = Array.prototype.slice.call(files);
		var errors = [];
		function next() {
			if (list.length === 0) {
				// Opening the next file clears the message, so the errors are shown at the end.
				if (errors.length > 0) {
					showMessage(errors.join(" · "));
				}
				return;
			}
			var file = list.shift();
			var reader = new FileReader();
			reader.onload = function() {
				if (!loadText(reader.result, file.name)) {
					errors.push($("message").textContent);
				}
				next();
			};
			reader.onerror = function() {
				errors.push(file.name + ": " + t("readerror"));
				next();
			};
			reader.readAsText(file);
		}
		next();
	}

	/* Columns dialog */

	var dialogOrder = null;
	var dialogHidden = null;

	// Lists all columns met so far; those the shown file lacks are grayed out and cannot be selected,
	// but keep their place and their setting for files that have them.
	function openColumnsDialog() {
		dialogOrder = state.order.slice();
		dialogHidden = {};
		dialogOrder.forEach(function(name) { dialogHidden[name] = !!state.hidden[name]; });
		renderColumnsDialog();
		$("modalcolumns").style.display = "block";
	}

	function renderColumnsDialog() {
		var html = "";
		dialogOrder.forEach(function(name, i) {
			var absent = columnIndex(name) < 0;
			html += "<div" + (absent ? ' class="absent" title="' + esc(t("absentcolumn")) + '"' : "") + '>'
				+ '<button type="button" class="sbutton" data-move="-1" data-i="' + i + '" title="' + esc(t("up")) + '"'
				+ (i === 0 ? " disabled" : "") + ">" + GSV.icon("up") + '</button> <button type="button" class="sbutton" data-move="1" data-i="'
				+ i + '" title="' + esc(t("down")) + '"' + (i === dialogOrder.length - 1 ? " disabled" : "") + ">" + GSV.icon("down")
				+ '</button> <label><input type="checkbox" data-i="' + i + '"' + (dialogHidden[name] ? "" : " checked")
				+ (absent ? " disabled" : "") + "> " + esc(name) + "</label></div>";
		});
		$("collist").innerHTML = html;
	}

	function closeColumnsDialog(apply) {
		$("modalcolumns").style.display = "none";
		if (apply) {
			state.order = dialogOrder.slice();
			dialogOrder.forEach(function(name) { state.hidden[name] = dialogHidden[name]; });
			update();
		}
	}

	/* Events */

	function setupEvents() {
		$("fileinput").onchange = function() {
			loadFiles(this.files);
			this.value = "";
		};
		var tabbar = $("tabbar");
		tabbar.onclick = function(e) {
			var close = e.target.closest("[data-close]");
			if (close) {
				closeTab(Number(close.getAttribute("data-close")));
				return;
			}
			if (e.target.closest("#addtab")) {
				$("fileinput").click();
				return;
			}
			var tab = e.target.closest("[data-tab]");
			if (tab && Number(tab.getAttribute("data-tab")) !== current) {
				activateTab(Number(tab.getAttribute("data-tab")));
			}
		};
		function clearTabMarks() {
			var all = tabbar.querySelectorAll(".tabdragover, .tabdragafter");
			for (var i = 0; i < all.length; i++) {
				all[i].classList.remove("tabdragover");
				all[i].classList.remove("tabdragafter");
			}
		}
		tabbar.addEventListener("dragstart", function(e) {
			var tab = e.target.closest("[data-tab]");
			if (tab) {
				dragTab = Number(tab.getAttribute("data-tab"));
				e.dataTransfer.effectAllowed = "move";
				e.dataTransfer.setData("text/plain", tab.title);
			}
		});
		// Anywhere in the tab bar, also right of the last tab; the mark shows the gap.
		tabbar.addEventListener("dragover", function(e) {
			if (dragTab === null) {
				return;
			}
			e.preventDefault();
			clearTabMarks();
			var place = tabGap(e.clientX, e.clientY);
			var all = tabbar.querySelectorAll("[data-tab]");
			// The mark stays on the line the gap was found in: after its last tab rather than before the
			// first tab of the next line.
			if (place.after) {
				all[place.gap - 1].classList.add("tabdragafter");
			} else if (place.gap < all.length) {
				all[place.gap].classList.add("tabdragover");
			}
		});
		tabbar.addEventListener("drop", function(e) {
			if (dragTab !== null) {
				e.preventDefault();
				e.stopPropagation();
				moveTab(dragTab, tabGap(e.clientX, e.clientY).gap);
			}
			dragTab = null;
			clearTabMarks();
		});
		tabbar.addEventListener("dragend", function() {
			dragTab = null;
			clearTabMarks();
		});
		document.body.addEventListener("dragover", function(e) {
			var types = e.dataTransfer ? e.dataTransfer.types : null;
			if (types && Array.prototype.indexOf.call(types, "Files") >= 0) {
				e.preventDefault();
				document.body.classList.add("dropzone");
			}
		});
		document.body.addEventListener("dragleave", function(e) {
			if (e.target === document.body || !document.body.contains(e.relatedTarget)) {
				document.body.classList.remove("dropzone");
			}
		});
		document.body.addEventListener("drop", function(e) {
			document.body.classList.remove("dropzone");
			if (e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files.length > 0) {
				e.preventDefault();
				loadFiles(e.dataTransfer.files);
			}
		});
		["en", "de"].forEach(function(lan) {
			$(lan + "lan").onclick = function() {
				state.lan = lan;
				update();
			};
		});
		$("nightmode").onclick = function() {
			state.dark = !state.dark;
			update();
		};
		$("viewtable").onclick = function() {
			state.view = "table";
			showAll = false;
			update();
		};
		$("viewtree").onclick = function() {
			state.view = "tree";
			showAll = false;
			update();
		};
		// Opens or closes all nodes, in all tabs: the nodes opened or closed one by one follow again.
		$("expanded").onchange = function() {
			state.expanded = this.checked;
			tabs.forEach(function(tab) {
				if (tab.tree) {
					tab.tree.nodes.forEach(function(node) { delete node.open; });
				}
			});
			clearSearchClosed();
			update();
		};
		var searchTimer = null;
		$("searchfield").oninput = function() {
			state.search = this.value;
			saveSettings();
			showAll = false;
			clearSearchClosed();
			// For large files, render once typing pauses.
			clearTimeout(searchTimer);
			if (data && data.rows.length > MAX_ROWS) {
				searchTimer = setTimeout(render, 100);
			} else {
				render();
			}
		};
		$("clearsearch").onclick = function() {
			$("searchfield").value = "";
			state.search = "";
			saveSettings();
			showAll = false;
			clearSearchClosed();
			render();
			$("searchfield").focus();
		};
		$("colorby").onchange = function() {
			state.colorBy = this.value;
			update();
		};
		$("logscale").onchange = function() {
			state.log = this.checked;
			update();
		};
		$("histobins").onchange = function() {
			state.histoBins = Number(this.value);
			update();
		};
		var body = $("datatable").tBodies[0];
		var popup = $("histopopup");
		body.addEventListener("mouseover", function(e) {
			var cell = e.target.closest("td.histo");
			if (!cell || !data) {
				return;
			}
			var row = data.rows[Number(cell.getAttribute("data-row"))];
			var histogram = GSV.histogram.coarsen(row.values[Number(cell.getAttribute("data-col"))], state.histoBins);
			var nameCol = columnIndex("name");
			var name = nameCol >= 0 && row.values[nameCol] !== null ? row.values[nameCol] : "";
			popup.innerHTML = GSV.histogram.large(histogram, esc(name) + " – " + GSV.csv.sum(histogram) + " " + esc(t("reads")),
				esc(t("part")));
			popup.style.display = "block";
			placePopup(e);
		});
		body.addEventListener("mousemove", function(e) {
			if (popup.style.display === "block") {
				placePopup(e);
			}
		});
		body.addEventListener("mouseout", function(e) {
			var cell = e.target.closest("td.histo");
			if (cell && !cell.contains(e.relatedTarget)) {
				popup.style.display = "none";
			}
		});
		// Next to the pointer, but within the window.
		function placePopup(e) {
			var w = popup.offsetWidth || 540;
			var h = popup.offsetHeight || 270;
			var x = e.clientX + 16;
			var y = e.clientY + 16;
			if (x + w > window.innerWidth) {
				x = Math.max(0, e.clientX - w - 16);
			}
			if (y + h > window.innerHeight) {
				y = Math.max(0, e.clientY - h - 16);
			}
			popup.style.left = x + "px";
			popup.style.top = y + "px";
		}
		$("subsearch").onchange = function() {
			state.subsearch = this.checked;
			showAll = false;
			clearSearchClosed();
			update();
		};
		$("subtreesort").onchange = function() {
			state.subtree = this.checked;
			update();
		};
		$("indentby").onchange = function() {
			state.indentBy = this.value;
			update();
		};
		$("minindent").onchange = function() {
			state.minIndent = this.checked;
			update();
		};
		$("showall").onclick = function() {
			showAll = true;
			render();
		};
		$("resetsettings").onclick = resetSettings;
		$("columnsbutton").onclick = openColumnsDialog;
		$("colsok").onclick = function() { closeColumnsDialog(true); };
		$("colsall").onclick = function() {
			dialogOrder.forEach(function(name) {
				if (columnIndex(name) >= 0) {
					dialogHidden[name] = false;
				}
			});
			renderColumnsDialog();
		};
		$("colsdefault").onclick = function() {
			// The columns of the file in its order, then the others in theirs.
			var names = data.columns.map(function(c) { return c.name; });
			dialogOrder = names.concat(dialogOrder.filter(function(name) { return names.indexOf(name) < 0; }));
			dialogOrder.forEach(function(name) { dialogHidden[name] = DEFAULT_COLUMNS.indexOf(name) < 0; });
			renderColumnsDialog();
		};
		$("modalcolumns").onclick = function(e) {
			if (e.target === this) {
				closeColumnsDialog(false);
			}
		};
		$("collist").onclick = function(e) {
			var button = e.target.closest("button[data-move]");
			if (button) {
				var i = Number(button.getAttribute("data-i"));
				var j = i + Number(button.getAttribute("data-move"));
				var name = dialogOrder[i];
				dialogOrder[i] = dialogOrder[j];
				dialogOrder[j] = name;
				renderColumnsDialog();
				return;
			}
			var box = e.target.closest("input[type=checkbox]");
			if (box) {
				dialogHidden[dialogOrder[Number(box.getAttribute("data-i"))]] = !box.checked;
			}
		};
		document.addEventListener("keydown", function(e) {
			if (e.key === "Escape" && $("modalcolumns").style.display !== "none") {
				closeColumnsDialog(false);
			}
		});

		var thead = $("datatable").tHead;
		thead.onclick = function(e) {
			var th = e.target.closest("th[data-col]");
			if (!th) {
				return;
			}
			var name = th.getAttribute("data-col");
			if (state.sort && state.sort.name === name) {
				state.sort.asc = !state.sort.asc;
			} else {
				// Numbers first from the largest, text from A.
				state.sort = { name: name, asc: !data.columns[columnIndex(name)].numeric };
			}
			update();
		};
		thead.addEventListener("dragstart", function(e) {
			var th = e.target.closest("th[data-col]");
			if (th) {
				dragColumn = th.getAttribute("data-col");
				e.dataTransfer.effectAllowed = "move";
				e.dataTransfer.setData("text/plain", dragColumn);
			}
		});
		thead.addEventListener("dragover", function(e) {
			var th = e.target.closest("th[data-col]");
			if (th && dragColumn !== null) {
				e.preventDefault();
				var all = thead.querySelectorAll("th.dragover");
				for (var i = 0; i < all.length; i++) {
					all[i].classList.remove("dragover");
				}
				th.classList.add("dragover");
			}
		});
		thead.addEventListener("drop", function(e) {
			var th = e.target.closest("th[data-col]");
			if (th && dragColumn !== null) {
				e.preventDefault();
				e.stopPropagation();
				moveColumn(dragColumn, th.getAttribute("data-col"));
				dragColumn = null;
				update();
			}
		});
		thead.addEventListener("dragend", function() {
			dragColumn = null;
			var all = thead.querySelectorAll("th.dragover");
			for (var i = 0; i < all.length; i++) {
				all[i].classList.remove("dragover");
			}
		});

		$("datatable").tBodies[0].onclick = function(e) {
			var toggle = e.target.closest(".toggle[data-node]");
			if (toggle) {
				var node = tree.nodes[Number(toggle.getAttribute("data-node"))];
				if (isShownOpen(node)) {
					node.open = false;
					node.searchClosed = true;
				} else {
					node.open = true;
					delete node.searchClosed;
				}
				render();
			}
		};
	}

	/* Files given in the URL */

	// Opens the files given as index.html?url=...&name=...; several url/name pairs give several tabs,
	// in their order. A name belongs to the url before it and may be left out. lan=de or lan=en sets the
	// language. gweb opens its job results this way.
	function loadParams() {
		var params = new URLSearchParams(window.location.search);
		var lan = params.get("lan");
		if (lan && GSV.i18n[lan]) {
			state.lan = lan;
		}
		var files = [];
		params.forEach(function(value, key) {
			if (key === "url") {
				files.push({ url: value, name: null });
			} else if (key === "name" && files.length > 0 && files[files.length - 1].name === null) {
				files[files.length - 1].name = value;
			}
		});
		var errors = [];
		function next(i) {
			if (i >= files.length) {
				if (errors.length > 0) {
					showMessage(errors.join(" · "));
				}
				return;
			}
			var url = files[i].url;
			var name = files[i].name || decodeURIComponent(url.split("?")[0].split("/").pop()) || url;
			var request = new XMLHttpRequest();
			request.onreadystatechange = function() {
				if (request.readyState !== 4) {
					return;
				}
				if (request.status === 200) {
					if (!loadText(request.responseText, name)) {
						errors.push($("message").textContent);
					}
				} else if (request.status === 401 || request.status === 403) {
					errors.push(name + ": " + t("unauthorized"));
				} else {
					errors.push(name + ": " + t("httperror").replace("{status}", request.status === 0 ? "-"
						: request.status + " " + request.statusText));
				}
				next(i + 1);
			};
			request.open("GET", url, true);
			request.send();
		}
		next(0);
	}

	function init() {
		baseTitle = document.title || baseTitle;
		var icons = document.querySelectorAll(".ficon");
		for (var i = 0; i < icons.length; i++) {
			icons[i].outerHTML = GSV.icon(icons[i].getAttribute("data-icon"), icons[i].getAttribute("data-cls") || "featherc");
		}
		loadSettings();
		$("searchfield").value = state.search;
		setupEvents();
		loadParams();
		update();
	}

	if (typeof document !== "undefined") {
		// Set before the page is drawn, so that the night mode does not start with a flash of white.
		document.documentElement.classList.toggle("dark", isDark(GSV.settings.load()));
		document.addEventListener("DOMContentLoaded", init);
	}

	return { init: init, loadText: loadText, state: state, MAX_ROWS: MAX_ROWS,
		tabCount: function() { return tabs.length; }, currentTab: function() { return current; } };
})();
