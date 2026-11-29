/* Software: genestrip, License: Apache 2.0 subject to “Commons Clause” License Condition v1.0, Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de) */
// Reads the CSV files of Genestrip's match and ftmatch goals: ';'-separated, one header line, each line
// ending in ';'. The columns are taken from the header, so files of any Genestrip version can be read.

var GSV = typeof GSV === "undefined" ? {} : GSV;

GSV.csv = (function() {
	var NUMBER = /^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/;
	// A histogram as gdmatch writes it: [c1,c2,...].
	var HISTOGRAM = /^\[\s*\d+(\s*,\s*\d+)*\s*\]$/;
	var INTEGER = /^[-+]?\d+$/;
	// Columns holding ids. They are kept as text: ftmatch writes ids with leading zeros (such as 002) for
	// the nodes it adds, and these differ from the tax ids without them.
	var ID_COLUMNS = ["taxid", "parent taxid"];

	function splitLine(line, delimiter) {
		var cells = line.split(delimiter);
		// Each line ends with the delimiter.
		if (cells.length > 0 && cells[cells.length - 1] === "") {
			cells.pop();
		}
		return cells;
	}

	function detectDelimiter(header) {
		var best = ";";
		var bestCount = header.split(";").length;
		[",", "\t"].forEach(function(d) {
			var count = header.split(d).length;
			if (count > bestCount) {
				best = d;
				bestCount = count;
			}
		});
		return best;
	}

	/**
	 * Parses the text of a CSV file into {columns, rows}. A column is {index, name, numeric, integer, id,
	 * histogram, bins}; a row is {index, values}, where a value is a number for numeric columns, an array
	 * of numbers for histogram columns (whose values all read [c1,c2,...]; bins is the length of the
	 * longest), a string otherwise, and null if the cell is empty.
	 */
	function parse(text) {
		var lines = text.replace(/\r\n?/g, "\n").split("\n");
		while (lines.length > 0 && lines[lines.length - 1].trim() === "") {
			lines.pop();
		}
		if (lines.length === 0) {
			throw new Error("empty");
		}
		var delimiter = detectDelimiter(lines[0]);
		var names = splitLine(lines[0], delimiter).map(function(n) { return n.trim(); });
		if (names.length < 2) {
			throw new Error("noheader");
		}
		var columns = names.map(function(name, i) {
			var id = ID_COLUMNS.indexOf(name) >= 0;
			return { index: i, name: name, numeric: !id, integer: !id, id: id, histogram: !id, bins: 0 };
		});
		var raw = [];
		for (var i = 1; i < lines.length; i++) {
			if (lines[i].trim() === "") {
				continue;
			}
			var cells = splitLine(lines[i], delimiter);
			for (var j = 0; j < columns.length; j++) {
				var cell = j < cells.length ? cells[j].trim() : "";
				if (cell !== "" && columns[j].histogram && !HISTOGRAM.test(cell)) {
					columns[j].histogram = false;
				}
				if (cell !== "" && columns[j].numeric) {
					if (!NUMBER.test(cell) && cell !== "NaN" && cell !== "Infinity" && cell !== "-Infinity") {
						columns[j].numeric = false;
						columns[j].integer = false;
					} else if (!INTEGER.test(cell)) {
						columns[j].integer = false;
					}
				}
			}
			raw.push(cells);
		}
		var rows = raw.map(function(cells, i) {
			var values = new Array(columns.length);
			for (var j = 0; j < columns.length; j++) {
				var cell = j < cells.length ? cells[j].trim() : "";
				if (cell === "") {
					values[j] = null;
				} else if (columns[j].histogram) {
					values[j] = cell.substring(1, cell.length - 1).split(",").map(Number);
					columns[j].bins = Math.max(columns[j].bins, values[j].length);
				} else if (columns[j].numeric) {
					values[j] = Number(cell);
				} else {
					values[j] = cell;
				}
			}
			return { index: i, values: values };
		});
		// A column without any value is neither numeric nor a histogram.
		columns.forEach(function(c) {
			if (!rows.some(function(r) { return r.values[c.index] !== null; })) {
				c.numeric = false;
				c.integer = false;
				c.histogram = false;
			}
		});
		return { columns: columns, rows: rows, kind: kind(columns) };
	}

	// The kind of file: "match" for match and ftmatch, "dbinfo" for the database info of dbinfo and
	// ftdbinfo, "csv" for others.
	function kind(columns) {
		var names = columns.map(function(c) { return c.name; });
		if (names.indexOf("stored kmers") >= 0) {
			return "dbinfo";
		}
		return names.indexOf("reads") >= 0 ? "match" : "csv";
	}

	/** Returns the sum of a histogram. */
	function sum(histogram) {
		var s = 0;
		for (var i = 0; i < histogram.length; i++) {
			s += histogram[i];
		}
		return s;
	}

	/**
	 * Formats a value for display: integers as they are, other numbers with four significant digits, a
	 * histogram as its sum.
	 */
	function format(value, column) {
		if (value === null || value === undefined) {
			return "";
		}
		if (Array.isArray(value)) {
			return String(sum(value));
		}
		if (typeof value !== "number" || column.integer || column.id) {
			return String(value);
		}
		if (!isFinite(value)) {
			return String(value);
		}
		if (value === 0) {
			return "0";
		}
		var abs = Math.abs(value);
		if (abs >= 1e7 || abs < 1e-4) {
			return value.toExponential(3);
		}
		return String(Number(value.toPrecision(4)));
	}

	// One collator for all comparisons: localeCompare with options builds a new one each time, which
	// made sorting 63,000 names by text take seconds.
	var COLLATOR = typeof Intl !== "undefined" ? new Intl.Collator(undefined, { numeric: true, sensitivity: "base" }) : null;

	/** Compares two values for sorting, histograms by their sums; empty values come last in both directions. */
	function compare(a, b, ascending) {
		if (a === null || b === null) {
			return a === b ? 0 : (a === null ? 1 : -1);
		}
		if (Array.isArray(a) && Array.isArray(b)) {
			a = sum(a);
			b = sum(b);
		}
		var c;
		if (typeof a === "number" && typeof b === "number") {
			c = a - b;
		} else {
			c = COLLATOR ? COLLATOR.compare(String(a), String(b)) : String(a).localeCompare(String(b));
		}
		return ascending ? c : -c;
	}

	return { parse: parse, format: format, compare: compare, sum: sum };
})();
