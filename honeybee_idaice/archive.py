"""Archive a folder to an idm file."""
import py7zr
import pathlib
import lzma


def zip_folder_to_idm(folder: pathlib.Path, idm_file: pathlib.Path):
    """
    Create an idm file from a folder.

    Args:
        folder: An input folder that includes the idm file and folders.
        idm_file: The output idm file.

    """
    filters = [
        {"id": lzma.FILTER_LZMA2, "preset": 7 | lzma.PRESET_EXTREME},
    ]
    with py7zr.SevenZipFile(idm_file, 'w', filters=filters) as archive:
        for f in pathlib.Path(folder).glob('*'):
            archive.writeall(f, f.relative_to(folder))


def unzip_idm_to_folder(idm_file: pathlib.Path, folder: pathlib.Path):
    """Extract an idm file to a folder.

    Args:
        idm_file: The input idm file.
        folder: The target folder into which the idm file will be extracted.
    """
    with py7zr.SevenZipFile(idm_file, 'r') as archive:
        archive.extractall(path=folder)
