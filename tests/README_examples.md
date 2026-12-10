## Example Simulations

This folder contains input data for sample simulations. Additional cases may be added by the developers or by users in the future.

The following points are important to note:

* Most provided run configuration files (*.rcf) have not been converted to the newest format (presently 2026-11-23) yet. Accordingly, not all features of MoT-Voellmy are available without upgrading the RCF to the newest format. When doing so, compare the file to be upgraded to `src/MoT-Voellmy/input/input_template_Voellmy_2026-11-23.rcf`.
* Users must adapt the paths in the RCFs to their file system and operation system – most provided RCFs are using forward slashes (/) to separate directories, while MS Windows uses backslashes (\\).

If QGIS is used for visualization, the files with names ending in `.qgz` can be opened directly from QGIS. The `.qml` files define rendering styles, where `h` and `s` refer to flow or deposit depth and to speed, respectively. Next in the filename is the displayed range in m or m/s, and then the number of intervals. These styles can easily be modified in QGIS by applying them to a data set, changing parameters under the menu points `Properties – Symbology` or `Properties – Transparency` and then saving them under a different, suitable name.

Where available, see the README files in the main directory of each case for further information.