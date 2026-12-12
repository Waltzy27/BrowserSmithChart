Browser Smith Chart RF suite __VERSION__ - offline package for macOS
===================================================================

RUN IT
  Double-click BrowserSmithChart.html. It opens in Safari, Chrome or Firefox and
  works with no internet connection and nothing to install.
  The whole app (code, fonts, equations, example data files) is inside that one file.
  "Open Smith Chart.command" does the same from Finder. The first time, macOS may
  block it as an unidentified developer: right-click it > Open > Open (or just use
  the .html file).

SAVED WORK
  Autosave and the project library are kept in the browser's storage for this file.
  If you move or rename the HTML file, or open it in a different browser, it starts
  fresh. Use Data > Save project to keep a portable .json copy of your work, and
  Data > Open project to load it anywhere (including the online version).
==================================================================
DIFFERENCES FROM THE ONLINE VERSION
  - The version menu cannot list other versions while offline.
  - Large Touchstone files are parsed on the main thread (browsers block background
    workers for files opened from disk); this only matters for files of many MB.
==================================================================
Online version: https://waltzy27.github.io/BrowserSmithChart/
Source and releases: https://github.com/Waltzy27/BrowserSmithChart
