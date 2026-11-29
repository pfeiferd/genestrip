/* Software: genestrip, License: Apache 2.0 subject to “Commons Clause” License Condition v1.0, Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de) */
// The histograms of gdmatch, the reads per part of a genome: coarsening, a small chart for a table cell
// and a large one shown on mouse-over.

var GSV = typeof GSV === "undefined" ? {} : GSV;

GSV.histogram = (function() {
	var LARGE_WIDTH = 520;
	var LARGE_HEIGHT = 240;
	var MARGIN_LEFT = 48;
	var MARGIN_RIGHT = 8;
	var MARGIN_TOP = 8;
	var MARGIN_BOTTOM = 22;

	/**
	 * Merges neighbouring parts so that the histogram has the given number of parts. Returns it as it is
	 * if parts is 0 or does not divide its length.
	 */
	function coarsen(histogram, parts) {
		if (!parts || parts >= histogram.length || histogram.length % parts !== 0) {
			return histogram;
		}
		var factor = histogram.length / parts;
		var res = new Array(parts);
		for (var i = 0; i < parts; i++) {
			var s = 0;
			for (var j = i * factor; j < (i + 1) * factor; j++) {
				s += histogram[j];
			}
			res[i] = s;
		}
		return res;
	}

	function gcd(a, b) {
		while (b) {
			var t = a % b;
			a = b;
			b = t;
		}
		return a;
	}

	/** Returns the divisors of n, descending. */
	function divisors(n) {
		var res = [];
		for (var d = n; d >= 1; d--) {
			if (n % d === 0) {
				res.push(d);
			}
		}
		return res;
	}

	function max(histogram) {
		var m = 0;
		for (var i = 0; i < histogram.length; i++) {
			m = Math.max(m, histogram[i]);
		}
		return m;
	}

	/**
	 * Returns a small chart of the histogram for a table cell: one filled step path, scaled to the cell
	 * and to the histogram's own maximum.
	 */
	function small(histogram) {
		var n = histogram.length;
		var m = max(histogram);
		var h = 100;
		var d = "M0," + h;
		for (var i = 0; i < n; i++) {
			var y = m > 0 ? h - histogram[i] * h / m : h;
			d += "V" + y.toFixed(1) + "H" + (i + 1);
		}
		d += "V" + h + "Z";
		return '<svg class="histosmall" viewBox="0 0 ' + n + " " + h + '" preserveAspectRatio="none"><path d="' + d
			+ '"/></svg>';
	}

	/**
	 * Returns a large chart of the histogram: one bar per part, the maximum and zero on the y axis, the
	 * first and last part on the x axis, and a title.
	 */
	function large(histogram, title, partLabel) {
		var n = histogram.length;
		var m = max(histogram);
		var w = LARGE_WIDTH - MARGIN_LEFT - MARGIN_RIGHT;
		var h = LARGE_HEIGHT - MARGIN_TOP - MARGIN_BOTTOM;
		var bar = w / n;
		var svg = '<svg class="histolarge" width="' + LARGE_WIDTH + '" height="' + LARGE_HEIGHT + '">';
		for (var i = 0; i < n; i++) {
			if (histogram[i] > 0) {
				var bh = histogram[i] * h / m;
				svg += '<rect x="' + (MARGIN_LEFT + i * bar).toFixed(2) + '" y="' + (MARGIN_TOP + h - bh).toFixed(2)
					+ '" width="' + Math.max(bar - (bar > 3 ? 1 : 0), 0.5).toFixed(2) + '" height="' + bh.toFixed(2)
					+ '"><title>' + partLabel + " " + (i + 1) + ": " + histogram[i] + "</title></rect>";
			}
		}
		var axis = 'class="histoaxis"';
		svg += "<line " + axis + ' x1="' + MARGIN_LEFT + '" y1="' + (MARGIN_TOP + h) + '" x2="' + (MARGIN_LEFT + w)
			+ '" y2="' + (MARGIN_TOP + h) + '"/>';
		svg += "<line " + axis + ' x1="' + MARGIN_LEFT + '" y1="' + MARGIN_TOP + '" x2="' + MARGIN_LEFT + '" y2="'
			+ (MARGIN_TOP + h) + '"/>';
		svg += '<text class="histolabel" x="' + (MARGIN_LEFT - 4) + '" y="' + (MARGIN_TOP + 10)
			+ '" text-anchor="end">' + m + "</text>";
		svg += '<text class="histolabel" x="' + (MARGIN_LEFT - 4) + '" y="' + (MARGIN_TOP + h)
			+ '" text-anchor="end">0</text>';
		svg += '<text class="histolabel" x="' + MARGIN_LEFT + '" y="' + (LARGE_HEIGHT - 6) + '">1</text>';
		svg += '<text class="histolabel" x="' + (MARGIN_LEFT + w) + '" y="' + (LARGE_HEIGHT - 6)
			+ '" text-anchor="end">' + n + "</text>";
		svg += '<text class="histolabel" x="' + (MARGIN_LEFT + w / 2) + '" y="' + (LARGE_HEIGHT - 6)
			+ '" text-anchor="middle">' + partLabel + "</text>";
		svg += "</svg>";
		return '<div class="histotitle">' + title + "</div>" + svg;
	}

	return { coarsen: coarsen, gcd: gcd, divisors: divisors, small: small, large: large };
})();
