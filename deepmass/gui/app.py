# -*- coding: utf-8 -*-
"""Desktop entry point for the DeepMASS v2.1 PyQt GUI."""
from __future__ import annotations

import argparse
import os
import sys


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="DeepMASS v2.1 desktop GUI")
    ap.add_argument("--theme", choices=["dark", "light"], default="light")
    ap.add_argument("--lang", choices=["auto", "zh", "en"], default="en",
                    help="GUI language (default: en; auto follows the system)")
    ap.add_argument("--data-version", choices=["nist", "opensource"], default=None,
                    help="reference library: nist (default) or opensource (v0.99.1)")
    ap.add_argument("--no-load", action="store_true",
                    help="do not load reference assets (UI/layout development)")
    ap.add_argument("--screenshot", default=None,
                    help="save a window screenshot and exit (use with --no-load)")
    args = ap.parse_args(argv)

    from PyQt5 import QtCore, QtGui, QtWidgets

    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)
    app = QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("DeepMASS")
    app.setApplicationVersion("2.1.0")
    app.setStyle("Fusion")
    families = set(QtGui.QFontDatabase().families())
    family = ("Microsoft YaHei UI" if "Microsoft YaHei UI" in families
              else "Segoe UI")
    app.setFont(QtGui.QFont(family, 10))

    from deepmass.gui.main_window import MainWindow
    from deepmass.gui import theme
    from deepmass.paths import app_dir, data_dir_for

    app.setStyleSheet(theme.qss(args.theme))
    language = None if args.lang == "auto" else args.lang

    if (getattr(sys, "frozen", False) and not args.no_load
            and not os.environ.get("DEEPMASS_SKIP_DOWNLOAD")):
        from deepmass.bootstrap import ensure_runtime_assets, missing_assets
        base = app_dir()
        pending = missing_assets(base)
        if pending:
            dlg = QtWidgets.QProgressDialog("Preparing DeepMASS assets...", "", 0, 1000)
            dlg.setWindowTitle("DeepMASS")
            dlg.setCancelButton(None)
            dlg.setWindowModality(QtCore.Qt.WindowModal)
            dlg.setMinimumDuration(0)
            dlg.setValue(0)
            dlg.show()
            app.processEvents()

            def _progress(label, done, total):
                dlg.setLabelText(f"Downloading {label}...")
                if total:
                    dlg.setValue(min(1000, int(1000 * done / total)))
                app.processEvents()

            try:
                warnings = ensure_runtime_assets(base, progress=_progress)
            except Exception as exc:
                dlg.close()
                QtWidgets.QMessageBox.critical(
                    None, "DeepMASS",
                    f"Failed to download required data/model files:\n{exc}")
                return 1
            finally:
                dlg.close()
            if warnings:
                QtWidgets.QMessageBox.warning(None, "DeepMASS", "\n".join(warnings))

    data_path = os.environ.get("DEEPMASS_DATA_DIR")
    if not data_path and args.data_version:
        data_path = str(data_dir_for(args.data_version))
    window = MainWindow(load_assets=not args.no_load, theme_name=args.theme,
                        language=language, data_dir=data_path)
    window.show()
    window._center_on_screen()

    if args.screenshot:
        def capture():
            try:
                window.grab().save(args.screenshot)
                print(f"saved {args.screenshot}")
            finally:
                app.quit()
        QtCore.QTimer.singleShot(900, capture)

    return app.exec_()


if __name__ == "__main__":
    raise SystemExit(main())

