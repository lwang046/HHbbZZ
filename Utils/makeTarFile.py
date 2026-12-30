import tarfile
import os

EXCLUDE_FILES = [".tmp", ".log", ".stdout", ".stderr"]

def filter_function(tarinfo):
    """
    Helper function for creating the tarball.

    This function filters out unwanted files to be added to the tarball.

    Arguments:
        tarinfo {TarInfo} -- TarInfo object

    Returns:
        bool -- True if the file should be included, False otherwise.
    """
    # MELA recreates these links in the job directory. Their absolute targets
    # point to the CMSSW area where the interactive skim ran.
    if tarinfo.issym() and os.path.isabs(tarinfo.linkname) and "/JHUGenMELA/MELA/data/" in tarinfo.linkname:
        return None
    if os.path.splitext(tarinfo.name)[1] in EXCLUDE_FILES:
        return None
    else:
        return tarinfo

def make_tarfile(source_dir, output_filename):
    """
    Create a tarball from a given directory.

    Arguments:
        source_dir {string} -- Name of the directory to be tarballed.
        output_filename {string} -- Output file name for the tarball.
    """
    with tarfile.open(output_filename, "w:gz") as tar:
        print("make_tarfile:: Started creating tar file...")
        tar.add(source_dir, arcname=os.path.basename(source_dir), filter=filter_function)
        print("make_tarfile:: Done...")
