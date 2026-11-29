/* Software: genestrip, License: Apache 2.0 subject to “Commons Clause” License Condition v1.0, Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de) */
// Keeps the settings of the viewer in a cookie. Browsers that take no cookies for pages opened as a
// local file (file://), such as Chrome, get them in the local storage instead.

var GSV = typeof GSV === "undefined" ? {} : GSV;

GSV.settings = (function() {
	var NAME = "gsviewer";
	var MAX_AGE = 365 * 24 * 3600;

	function readCookie() {
		var cookies = document.cookie ? document.cookie.split("; ") : [];
		for (var i = 0; i < cookies.length; i++) {
			var eq = cookies[i].indexOf("=");
			if (cookies[i].substring(0, eq) === NAME) {
				return decodeURIComponent(cookies[i].substring(eq + 1));
			}
		}
		return null;
	}

	function readStorage() {
		try {
			return window.localStorage ? window.localStorage.getItem(NAME) : null;
		} catch (e) {
			return null;
		}
	}

	/** Returns the stored settings, or an empty object. */
	function load() {
		var text = readCookie();
		if (text === null) {
			text = readStorage();
		}
		if (text) {
			try {
				var settings = JSON.parse(text);
				if (settings && typeof settings === "object") {
					return settings;
				}
			} catch (e) {
				// Unreadable settings are dropped.
			}
		}
		return {};
	}

	/** Stores the settings; returns "cookie", "storage" or null if neither could keep them. */
	function save(settings) {
		var text = JSON.stringify(settings);
		document.cookie = NAME + "=" + encodeURIComponent(text) + "; max-age=" + MAX_AGE + "; path=/; SameSite=Lax";
		if (readCookie() === text) {
			return "cookie";
		}
		try {
			if (window.localStorage) {
				window.localStorage.setItem(NAME, text);
				return "storage";
			}
		} catch (e) {
			// No storage available.
		}
		return null;
	}

	/** Removes the stored settings. */
	function clear() {
		document.cookie = NAME + "=; max-age=0; path=/; SameSite=Lax";
		try {
			if (window.localStorage) {
				window.localStorage.removeItem(NAME);
			}
		} catch (e) {
			// No storage available.
		}
	}

	return { load: load, save: save, clear: clear };
})();
