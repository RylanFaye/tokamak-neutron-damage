# Swap OpenMC's tungsten files for the TENDL-2019 ones and leave every other element alone.
# Why: the (n,2n) recoil data in the ENDF/B-VIII.0 tungsten files is flagged as questionable
# (Chen et al. 2021, https://doi.org/10.1016/j.fusengdes.2021.112594), which makes dpa too low.
import urllib.request                                        # lets Python download files
from pathlib import Path                                     # makes file paths easy to handle
import openmc                                                # knows where your nuclear data is
import openmc.data                                           # reads and writes the list of data files

SITE = "https://raw.githubusercontent.com/openmc-data-storage/TENDL-2019/main/h5_files/"  # where the files are
FOLDER = Path("tungsten_tendl").resolve()                    # folder the new tungsten files go in
NEW_LIST = Path("cross_sections_better_w.xml").resolve()     # new list of data files for OpenMC
TUNGSTEN = ["W180", "W182", "W183", "W184", "W186"]          # the five kinds of natural tungsten


def main():                                                  # everything the script does
    FOLDER.mkdir(exist_ok=True)                              # make the folder if it isn't there
    for name in TUNGSTEN:                                    # go through the five files
        file = FOLDER / f"{name}.h5"                         # where this one gets saved
        if not file.exists():                                # skip it if you already have it
            part = FOLDER / f"{name}.part"                   # temporary name while it downloads
            print("downloading", name)                       # say which file is coming
            urllib.request.urlretrieve(SITE + f"{name}.h5", part)  # download it
            part.rename(file)                                # give it its real name once it's complete

    library = openmc.data.DataLibrary.from_xml()             # read the list OpenMC uses now
    for name in TUNGSTEN:                                    # go through the five again
        library.remove_by_material(name)                     # take the old tungsten off the list
        library.register_file(FOLDER / f"{name}.h5")         # put the new tungsten on it
    library.export_to_xml(NEW_LIST)                          # save the new list, old one untouched
    print("saved", NEW_LIST)                                 # say where the new list is


if __name__ == "__main__":                                   # only run when you start this file
    main()                                                   # do it
