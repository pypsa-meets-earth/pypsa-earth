# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
"""

The script retrieve common datasets like exclusive economic zone polygons,
landcover data, hydrobasins, global electrcity demand datasets and
regional-tailored cutouts.

This rule downloads the data bundle from zenodo or google drive used as
a backup option and extracts it in the ``data``, ``resources`` and ``cutouts``
sub-directory. Temporal bundle data are deleted once downloaded and unzipped.

The :ref:`tutorial_electricity` uses a smaller data bundle referred as
`tutorial` used to run tutorials and tests.

The required bundles are downloaded automatically according tailoring to
a requested region when datasets are selected from the data bundles specified
in the bundle configuration ```bundle_config.yaml` file located in ``config``
folder.

Each data bundle entry has the following structure:

.. code:: yaml

  bundle_name:  # name of the bundle
    countries: [country code, region code or country list]  # list of countries represented in the databundle
    [tutorial: "any"]  # optional: true for tutorials, false (default) for full runs, "any" for both
    category: common/resources/data/cutouts  # category of data contained in the bundle:
    destination: "."  # folder where to unzip the files with respect to the repository root (\"\" or \".\")
    urls:  # list of urls by source, e.g. zenodo or google
      zenodo: {zenodo url}  # key to download data from zenodo
      gdrive: {google url}  # key to download data from google drive
      protectedplanet: {url}  # key to download data from protected planet; the url can contain {month:s} and {year:d} to let the workflow specify the current month and year
      direct: {url}  # key to download data directly from a url; if unzip option is enabled data are unzipped
      post:  # key to download data using an url post request; if unzip option is enabled data are unzipped
        url: {url}
        [post arguments]
    [unzip: true/false]  # (optional, default false) used in direct download technique to automatically unzip files
    output: [...]  # list of outputs of the databundle
    [disable_by_opt:]  # option to disable outputs from the bundle; it contains a dictionary of options, each one with
                       # each one with its output. When "all" is specified, the entire bundle is not executed
      [{option}: [outputs,...,/all]]  # list of options and the outputs to remove, or "all" corresponding to ignore everything

Depending on the country list that is asked to perform, all needed databundles are downloaded
according to the following rules:

- The bundle's ``tutorial`` field is used to match with the workflow's ``tutorial`` configuration parameter. The ``tutorial`` field is true for tutorial-only datasets,
false for datasets recommended in full-scale runs only (usually due to their high size),
"any" for datasets which work in any model, tutorial or full-scale. Omitted flags default to false.
- For every data category, the most suitable bundles are downloaded by order of
  number of countries matched: for every bundles matching the category,
  the algorithm sorts the bundles by the number of countries that are matched and starts
  downloading them starting from those matching more countries till all countries are matched
  or no more bundles are available
- For every bundle to download, it is given priority to the first bundle source,
  as listed in the ``urls`` option of each bundle configuration; when a source fails,
  the following source is used and so on


**Relevant Settings**

.. code:: yaml

    tutorial:  # configuration stating whether the tutorial is needed


.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`meta_cf`

**Outputs**

- ``data``: input data unzipped into the data folder
- ``resources``: input data unzipped into the resources folder
- ``cutouts``: input data unzipped into the cutouts folder

"""

import datetime as dt
import os
import re
import time
from pathlib import Path
from zipfile import ZipFile

import geopandas as gpd
import googledrivedownloader as gdd
import pandas as pd
import yaml
from _helpers import (
    BASE_DIR,
    configure_logging,
    create_country_list,
    create_logger,
    progress_retrieve,
)
from snakemake.script import Snakemake
from tqdm import tqdm

logger = create_logger(__name__)


def load_databundle_config(config: dict | str) -> dict:
    """
    Load databundle configurations from path file or dictionary

    Parameters
    ----------
    config : dict or str
        Configuration data for the databundles,
        either as a dictionary or as a path to a yaml file containing the configuration.

    Returns
    -------
    dict
        A dictionary containing the configuration for each databundle.
    """

    if type(config) is str:
        with open(config) as file:
            config = yaml.load(file, Loader=yaml.FullLoader)["databundles"]
    elif type(config) is not dict:
        logger.error("Impossible to load the databundle configuration")

    # parse the "countries" list specified in the file before processing
    for bundle_name in config:
        config[bundle_name]["countries"] = create_country_list(
            config[bundle_name]["countries"], iso_coding=False
        )

    return config


def download_and_unzip_zenodo(
    config: dict,
    rootpath: str,
    hot_run: bool = True,
    disable_progress: bool = False,
) -> bool:
    """
    download_and_unzip_zenodo(
        config, rootpath, dest_path, hot_run=True, disable_progress=False
    )

    Function to download and unzip the data from zenodo

    Parameters
    ----------
    config : dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    hot_run : bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    file_path = os.path.join(rootpath, f"tempfile_{resource}.zip")
    destination = os.path.join(BASE_DIR, config["destination"])
    url = config["urls"]["zenodo"]

    if hot_run:
        try:
            if os.path.exists(file_path):
                os.remove(file_path)

            logger.info(f"Downloading resource '{resource}' from cloud '{url}'")
            progress_retrieve(
                url,
                file_path,
                disable_progress=disable_progress,
            )
            logger.info("Extracting resources")
            with ZipFile(file_path, "r") as zipObj:
                # Extract all the contents of zip file in current directory
                zipObj.extractall(path=destination)

            os.remove(file_path)
            logger.info(f"Downloaded resource '{resource}' from cloud '{url}'.")
            return True

        except Exception as exc:
            logger.warning(
                f"Failed download resource '{resource}' from cloud '{url}': {exc}"
            )

            if os.path.exists(file_path):
                os.remove(file_path)

            return False

    return True


def download_and_unzip_gdrive(
    config: dict, rootpath: str, hot_run=True, disable_progress=False
) -> bool:
    """
    download_and_unzip_gdrive(config, rootpath, dest_path, hot_run=True,
    disable_progress=False)

    Function to download and unzip the data from google drive

    Parameters
    ----------
    config : Dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    hot_run : Bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : Bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    file_path = os.path.join(rootpath, f"tempfile_{resource}.zip")
    destination = os.path.join(BASE_DIR, config["destination"])
    url = config["urls"]["gdrive"]

    # retrieve file_id from path
    # cut the part before the ending \view
    partition_view = re.split(r"/view|\\view", str(url), 1)
    if len(partition_view) < 2:
        logger.error(
            f'Resource {resource} cannot be downloaded: "\\view" not found in url {url}'
        )
        return False

    # split url to get the file_id
    code_split = re.split(r"\\|/", partition_view[0])

    if len(code_split) < 2:
        logger.error(
            f'Resource {resource} cannot be downloaded: character "\\" not found in {partition_view[0]}'
        )
        return False

    # get file id
    file_id = code_split[-1]

    # if hot run enabled
    if hot_run:
        # remove file
        if os.path.exists(file_path):
            os.remove(file_path)
        # download file from google drive
        gdd.download_file_from_google_drive(
            file_id=file_id,
            dest_path=file_path,
            showsize=not disable_progress,
            unzip=False,
        )
        with ZipFile(file_path, "r") as zipObj:
            # Extract all the contents of zip file in current directory
            zipObj.extractall(path=destination)

        logger.info(f"Download resource '{resource}' from cloud '{url}'.")

        return True
    else:
        logger.error(f"Host gdrive not implemented")
        return False


def download_and_unzip_protectedplanet(
    config: dict, rootpath: str, attempts=3, hot_run=True, disable_progress=False
) -> bool:
    """
    download_and_unzip_protectedplanet(config, rootpath, dest_path,
    hot_run=True, disable_progress=False)

    Function to download and unzip the data by category from protectedplanet

    Parameters
    ----------
    config : Dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    attempts : int (default 3)
        Number of attempts to download the data by month.
        The download is attempted for the current and previous months according to the number of attempts
    hot_run : Bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : Bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    file_path = os.path.join(rootpath, f"tempfile_{resource}.zip")
    destination = os.path.join(BASE_DIR, config["destination"])
    url = config["urls"]["protectedplanet"]

    def get_first_day_of_month(date):
        return date.replace(day=1)

    def get_first_day_of_previous_month(date):
        return get_first_day_of_month(date - dt.timedelta(days=1))

    # starting from the next month to check the current and the previous after
    current_first_day = get_first_day_of_month(
        dt.datetime.today() + dt.timedelta(days=31)
    )

    if hot_run:
        if os.path.exists(file_path):
            os.remove(file_path)

        downloaded = False

        for i in range(attempts + 1):
            # customize url to current month
            month_MMM = current_first_day.strftime("%b")
            year_YYYY = current_first_day.year
            url_iter = url.format(month=month_MMM, year=year_YYYY)

            resource_iter = resource + " - " + month_MMM + " " + str(year_YYYY)

            try:
                logger.info(
                    f"Downloading resource '{resource_iter}' from cloud '{url_iter}'."
                )
                progress_retrieve(
                    url_iter, file_path, disable_progress=disable_progress
                )

                zip_obj = ZipFile(file_path, "r")

                # list of zip files, which contains the shape files
                zip_files = [
                    fname for fname in zip_obj.namelist() if fname.endswith(".zip")
                ]

                # if empty, the download failed
                if not zip_files:
                    raise Exception(
                        "Corrupted zip file downloaded from protectedplanet"
                    )

                # extract the nested zip files
                for fzip in zip_files:
                    # final path of the file
                    try:
                        inner_zipname = os.path.join(destination, fzip)

                        zip_obj.extract(fzip, path=destination)

                        dest_nested = os.path.join(destination, fzip.split(".")[0])

                        with ZipFile(inner_zipname, "r") as nested_zip:
                            nested_zip.extractall(path=dest_nested)

                        # remove inner zip file
                        os.remove(inner_zipname)

                        logger.info(f"{resource} - Successfully unzipped file '{fzip}'")
                    except Exception as exc:
                        logger.warning(
                            f"Exception while unzipping file '{fzip}' for {resource_iter}: skipped file ({exc})"
                        )

                # close and remove outer zip file
                zip_obj.close()
                os.remove(file_path)

                logger.info(
                    f"Downloaded resource '{resource_iter}' from cloud '{url_iter}'."
                )

                downloaded = True
                break
            except Exception as exc:
                logger.warning(
                    f"Failed download resource '{resource_iter}' from cloud '{url_iter}': {exc}"
                )
                current_first_day = get_first_day_of_previous_month(current_first_day)

    if not downloaded:
        logger.warning(
            f"All attempts ({attempts}) to download resource '{resource}' from protected planet failed."
        )

    return downloaded


def get_filename_from_url(url: str) -> str:
    """
    Get the name of the file to save from a download url.

    The last part of the url is used, without query string or fragment,
    e.g. ``https://zenodo.org/records/1/files/data.parquet?download=1``
    gives ``data.parquet``.

    Parameters
    ----------
    url : str
        Url to download data from

    Returns
    -------
    str
        Name of the file
    """
    return os.path.basename(url).split("?")[0].split("#")[0]


def download_and_unpack(
    url: str,
    file_path: str,
    resource: str,
    destination: str,
    headers: dict = None,
    hot_run: bool = True,
    unzip: bool = True,
    disable_progress: bool = False,
) -> bool:
    """
    download_and_unpack( url, file_path, resource, destination, headers=None,
    hot_run=True, unzip=True, disable_progress=False)

    A helper function to encapsulate retrieval and unzip

    Parameters
    ----------
    hot_run : Bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : Bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    if hot_run:
        if os.path.exists(file_path):
            os.remove(file_path)

        try:
            logger.info(f"Downloading resource '{resource}' from cloud '{url}'.")
            progress_retrieve(
                url, file_path, headers=headers, disable_progress=disable_progress
            )

            # if the file is a zipfile and unzip is enabled
            # then unzip it and remove the original file
            if unzip:
                with ZipFile(file_path, "r") as zipfile:
                    zipfile.extractall(destination)

                os.remove(file_path)
            logger.info(f"Downloaded resource '{resource}' from cloud '{url}'.")
            return True
        except Exception as exc:
            logger.warning(
                f"Failed download resource '{resource}' from cloud '{url}': {exc}"
            )
            return False


def download_and_unzip_direct(
    config: dict, rootpath: str, hot_run=True, disable_progress=False
) -> bool:
    """
    download_and_unzip_direct(config, rootpath, dest_path, hot_run=True,
    disable_progress=False)

    Function to download the data by category from a direct url with no processing.
    If in the configuration file the unzip is specified True, then the downloaded data is unzipped.

    Parameters
    ----------
    config : Dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    hot_run : Bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : Bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    destination = os.path.join(BASE_DIR, config["destination"])
    url = config["urls"]["direct"]

    file_path = os.path.join(destination, get_filename_from_url(url))

    unzip = config.get("unzip", False)
    downloaded = download_and_unpack(
        url=url,
        file_path=file_path,
        resource=resource,
        destination=destination,
        hot_run=hot_run,
        unzip=unzip,
        disable_progress=disable_progress,
    )

    return downloaded


def download_and_unzip_hydrobasins(
    config: dict, rootpath: str, hot_run=True, disable_progress=False
) -> bool:
    """
    download_and_unzip_basins(config, rootpath, dest_path, hot_run=True,
    disable_progress=False)

    Function to download and unzip the data for hydrobasins from HydroBASINS database
    available via https://www.hydrosheds.org/products/hydrobasins

    We are using data from the HydroSHEDS version 1 database
    which is © World Wildlife Fund, Inc. (2006-2022) and has been used herein under license.
    WWF has not evaluated our data pipeline and therefore gives no warranty regarding its
    accuracy, completeness, currency or suitability for any particular purpose.
    Portions of the HydroSHEDS v1 database incorporate data which are the intellectual property
    rights of © USGS (2006-2008), NASA (2000-2005), ESRI (1992-1998), CIAT (2004-2006),
    UNEP-WCMC (1993), WWF (2004), Commonwealth of Australia (2007), and Her Royal Majesty
    and the British Crown and are used under license. The HydroSHEDS v1 database and
    more information are available at https://www.hydrosheds.org.

    Parameters
    ----------
    config : Dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    hot_run : Bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : Bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    destination = os.path.join(BASE_DIR, config["destination"])
    url_templ = config["urls"]["hydrobasins"]["base_url"]
    suffix_list = config["urls"]["hydrobasins"]["suffixes"]

    level_code = config["level_code"]
    level_code = "{:02d}".format(int(level_code))

    all_downloaded = True

    for rg in suffix_list:
        url = url_templ + "hybas_" + rg + "_lev" + level_code + "_v1c.zip"
        file_path = os.path.join(destination, os.path.basename(url))

        all_downloaded &= download_and_unpack(
            url=url,
            file_path=file_path,
            resource=resource,
            destination=destination,
            headers={"User-agent": "Mozilla/5.0"},
            hot_run=hot_run,
            unzip=True,
            disable_progress=disable_progress,
        )

    return all_downloaded


def download_and_unzip_post(
    config: dict, rootpath: str, hot_run=True, disable_progress=False
) -> bool:
    """
    download_and_unzip_post(config, rootpath, dest_path, hot_run=True,
    disable_progress=False)

    Function to download the data by category from a post request.

    Parameters
    ----------
    config : dict
        Configuration data for the category to download
    rootpath : str
        Absolute path of the repository
    hot_run : bool (default True)
        When true the data are downloaded
        When false, the workflow is run without downloading and unzipping
    disable_progress : bool (default False)
        When true the progress bar to download data is disabled

    Returns
    -------
    True when download is successful, False otherwise
    """
    resource = config["category"]
    destination = os.path.join(BASE_DIR, config["destination"])

    # load data for post method
    postdata = config["urls"]["post"]
    # remove url feature
    url = postdata.pop("url")

    file_path = os.path.join(destination, get_filename_from_url(url))

    if hot_run:
        if os.path.exists(file_path):
            os.remove(file_path)

        # try:
        logger.info(f"Downloading resource '{resource}' from cloud '{url}'.")

        progress_retrieve(
            url,
            file_path,
            data=postdata,
            disable_progress=disable_progress,
        )

        # if the file is a zipfile and unzip is enabled
        # then unzip it and remove the original file
        if config.get("unzip", False):
            with ZipFile(file_path, "r") as zipfile:
                zipfile.extractall(destination)

            os.remove(file_path)
        logger.info(f"Downloaded resource '{resource}' from cloud '{url}'.")
        # except:
        #     logger.warning(f"Failed download resource '{resource}' from cloud '{url}'.")
        #     return False

    return True


def _check_disabled_by_opt(config_bundle: dict, config_enable: dict) -> list:
    """
    Checks if the configbundle has conflicts with the enable configuration.

    Parameters
    ----------
    config_bundles : dict
        Dictionary of configurations for all available bundles
    config_enable : dict
        Dictionary of the enabled/disabled scripts

    Returns
    -------
    list
        List of disabled outputs
    """

    disabled_outs = []

    if "disable_by_opt" in config_bundle:
        disabled_config = config_bundle["disable_by_opt"]
        disabled_objs = [
            disabled_outputs
            for optname, disabled_outputs in disabled_config.items()
            if config_enable.get(optname, False)
        ]

        # merge all the lists unique elements
        all_disabled = []
        for tot_outs in disabled_objs:
            for out in tot_outs:
                if out not in all_disabled:
                    all_disabled.append(out)

        if "all" in all_disabled:
            disabled_outs = ["all"]
        elif "output" in config_enable:
            disabled_outs = list(set(all_disabled))

    return disabled_outs


def get_databundle_categories(
    config_bundles: dict,
    include_categories: list | None = None,
    exclude_categories: list | None = None,
) -> list:
    """
    get_databundle_categories(config_bundles, include_categories, exclude_categories)

    Function to get the list of categories of data to download from the configuration file

    Parameters
    ----------
    config_bundles : dict
        Dictionary of configurations for all available bundles
    include_categories : list, optional
        List of categories to include in the result
    exclude_categories : list, optional
        List of categories to exclude from the result

    Returns
    -------
    list
        List of categories of data to download
    """
    if include_categories is None:
        include_categories = []
    if exclude_categories is None:
        exclude_categories = []

    categories = list(
        set([config_bundles[conf]["category"] for conf in config_bundles])
        - set(exclude_categories)
    )

    if include_categories:
        categories = [cat for cat in categories if cat in include_categories]

    return sorted(categories)


def get_best_bundles_by_category(
    country_list: list,
    category: str,
    config_bundles: dict,
    tutorial: bool,
    config_enable: dict,
    raise_on_missing: bool = False,
) -> list:
    """
    get_best_bundles_by_category(country_list, category, config_bundles,
    tutorial)

    Function to get the best bundles that download the data for selected countries,
    given category and tutorial characteristics.

    The selected bundles shall adhere to the following criteria:
    - The bundles' tutorial parameter shall match the tutorial argument or be "any"
    - The bundles' category shall match the category of data to download
    - When multiple bundles are identified for the same set of users,
    the bundles matching more countries are first selected and more bundles
    are added until all countries are matched or no more bundles are available

    Parameters
    ----------
    country_list : list
        List of country codes for the countries to download
    category : str
        Category of the data to download
    config_bundles : dict
        Dictionary of configurations for all available bundles
    tutorial : bool
        Whether data for tutorial shall be downloaded
    config_enable : dict
        Dictionary of the enabled/disabled scripts
    raise_on_missing : bool
        (Optional) Raise an error when some countries are not covered
        by any bundle of the category; default False

    Returns
    -------
    list
        List of bundles to download
    """
    # dictionary with the number of match by configuration for tutorial/non-tutorial configurations
    df_matches = pd.DataFrame(columns=["bundle_name", "bundle_size", "n_matched"])

    for bname, bvalue in config_bundles.items():
        if (
            bvalue["category"] == category
            and bvalue.get("tutorial", False) in (tutorial, "any")
            and _check_disabled_by_opt(bvalue, config_enable) != ["all"]
        ):
            df_matches.loc[bname] = [
                bname,
                len(bvalue["countries"]),
                bvalue["n_matched"],
            ]

    df_matches["neg_bundle_size"] = -df_matches["bundle_size"]
    df_matches.sort_values(
        by=["n_matched", "neg_bundle_size"], inplace=True, ascending=False
    )

    returned_bundles = []
    remaining_countries = set(country_list)

    if not df_matches.empty:
        current_matched_countries = []

        for bname in df_matches.index:
            cbundle_list = set(config_bundles[bname]["countries"])

            # list of countries in the bundle that are not yet matched
            intersect = cbundle_list.intersection(remaining_countries)

            if intersect:
                current_matched_countries.extend(intersect)
                remaining_countries = remaining_countries.difference(intersect)

                returned_bundles.append(bname)

    if raise_on_missing and remaining_countries:
        raise ValueError(
            f"No '{category}' bundle available for the countries: "
            f"{sorted(remaining_countries)}"
        )

    return returned_bundles


def get_best_bundles(
    countries: list,
    config_bundles: dict,
    tutorial: bool,
    config_enable: dict,
    include_categories: list | None = None,
    exclude_categories: list | None = None,
    raise_on_missing: bool = False,
) -> list:
    """
    get_best_bundles(countries, category, config_bundles, tutorial)

    Function to get the best bundles that download the data for selected countries,
    given tutorial characteristics.

    First, the categories of data to download are identified in agreement to
    the bundles that match the list of countries and tutorial configuration.

    Then, the bundles to be downloaded shall adhere to the following criteria:
    - The bundles' tutorial parameter shall match the tutorial argument or be "any"
    - The bundles' category shall match the category of data to download
    - When multiple bundles are identified for the same set of users,
      the bundles matching more countries are first selected and more bundles
      are added until all countries are matched or no more bundles are available

    Parameters
    ----------
    countries : list
        List of country codes for the countries to download
    config_bundles : dict
        Dictionary of configurations for all available bundles
    tutorial : bool
        Whether data for tutorial shall be downloaded
    config_enable : dict
        Dictionary of the enabled/disabled scripts
    include_categories : list | None
        (Optional) Lists of config bundle categories to include; when empty
    exclude_categories : list | None
        (Optional) Lists of config bundle categories to exclude; when empty
    raise_on_missing : bool
        (Optional) Raise an error when some countries are not covered
        by the bundles of a category; default False

    Returns
    -------
    list
        List of bundles to download
    """
    databudles = dict(config_bundles)  # work on a copy

    # categories of data to download
    categories = get_databundle_categories(
        databudles, include_categories, exclude_categories
    )

    # identify matched countries for every bundle
    for bname in databudles:
        databudles[bname]["matched_countries"] = [
            c for c in databudles[bname]["countries"] if c in countries
        ]
        n_matched = len(databudles[bname]["matched_countries"])
        databudles[bname]["n_matched"] = n_matched

    # bundles to download
    bundles_to_download = []

    for cat in categories:
        selection_bundles = get_best_bundles_by_category(
            countries, cat, databudles, tutorial, config_enable, raise_on_missing
        )

        # check if non-empty dictionary
        if selection_bundles:
            bundles_to_download.extend(selection_bundles)

            if len(selection_bundles) > 1:
                logger.warning(
                    f"Multiple bundle data for category {cat}: "
                    + ", ".join(selection_bundles)
                )

    return sorted(bundles_to_download)


def get_best_bundles_in_snakemake(
    config: dict,
    include_categories: list | None = None,
    exclude_categories: list | None = None,
    required_output: str | None = None,
    raise_on_missing: bool = False,
) -> list:
    """
    Function to get the best bundles to download in snakemake, given the configuration file and the categories to include/exclude.

    Parameters
    ----------
    config : dict
        Configuration for the data bundles
    include_categories : list | None
        (Optional) Lists of config bundle categories to include; when empty
    exclude_categories : list | None
        (Optional) Lists of config bundle categories to exclude; when empty
    raise_on_missing : bool
        (Optional) Raise an error when some countries are not covered
        by the bundles of a category; default False

    required_output : str, optional
        Required output filename. Matching bundles must cover all selected countries.

    Returns
    -------
    list
        List of bundles to download
    """
    tutorial = config["tutorial"]
    countries = config["countries"]
    config_enable = config["enable"]

    config_bundles = load_databundle_config(config["databundles"])

    if required_output is not None:
        config_bundles = {
            name: bundle
            for name, bundle in config_bundles.items()
            if set(countries).issubset(bundle["countries"])
            and any(
                Path(output).name == required_output
                for output in bundle.get("output", [])
            )
        }

    bundles_to_download = get_best_bundles(
        countries,
        config_bundles,
        tutorial,
        config_enable,
        include_categories=include_categories,
        exclude_categories=exclude_categories,
        raise_on_missing=raise_on_missing,
    )

    if required_output is not None and not bundles_to_download:
        raise ValueError(
            f"No enabled bundle containing {required_output!r} "
            "covers all selected countries."
        )

    return bundles_to_download


def datafiles_retrivedatabundle(config: dict, bundles_to_download: list) -> list:
    """
    Function to get the output files from the bundles, given the target
    countries, tutorial settings, etc.

    Parameters
    ----------
    config : dict
        Configuration dictionary for the data bundles
    bundles_to_download : list
        List of bundles to download

    Returns
    -------
    list
        List of output files from the bundles to download
    """

    listoutputs = sorted(
        set(
            [
                inneroutput
                for bundlename in bundles_to_download
                for inneroutput in config["databundles"][bundlename]["output"]
                if "*" not in inneroutput
                or inneroutput.endswith("/")  # exclude directories
            ]
        )
    )

    return listoutputs


def merge_hydrobasins_shape(config_hydrobasin: dict, hydrobasins_level: int) -> None:
    """
    Merge all hydrobasin files into a global one
    """
    basins_path = os.path.join(BASE_DIR, config_hydrobasin["destination"])
    output_fl = os.path.join(BASE_DIR, config_hydrobasin["output"][0])

    files_to_merge = [
        "hybas_{0:s}_lev{1:02d}_v1c.shp".format(suffix, hydrobasins_level)
        for suffix in config_hydrobasin["urls"]["hydrobasins"]["suffixes"]
    ]
    gpdf_list = [None] * len(files_to_merge)
    logger.info("Merging hydrobasins files into: " + output_fl)
    for i, f_name in tqdm(enumerate(files_to_merge)):
        gpdf_list[i] = gpd.read_file(os.path.join(basins_path, f_name))
    fl_merged = gpd.GeoDataFrame(pd.concat(gpdf_list)).drop_duplicates(
        subset="HYBAS_ID", ignore_index=True
    )
    fl_merged.to_file(output_fl, driver="ESRI Shapefile")


def normalise_hydrobasins(config_hydrobasin: dict) -> None:
    """
    Adjust format of a tutorial hydrobasins dataset according to
    atlite expectations
    """
    basins_path = os.path.join(BASE_DIR, config_hydrobasin["destination"])
    output_fl = os.path.join(BASE_DIR, config_hydrobasin["output"][0])

    hydrobasins = gpd.read_file(basins_path)
    # In case africa-geoglows-catchment is used
    # column names and CRS must be adjusted accordingly
    if config_hydrobasin.get("tutorial", False) is True:
        hydrobasins = hydrobasins.rename(
            columns={
                "HydroID": "HYBAS_ID",
                "NextDownID": "NEXT_DOWN",
                "Shape_Leng": "DIST_MAIN",
            }
        )
        hydrobasins = hydrobasins.to_crs("EPSG:4326")

        defaults = {
            "HYBAS_ID": 1,
            "DIST_MAIN": 1.0,
            "NEXT_DOWN": 0,
        }

        for column, default in defaults.items():
            if column not in hydrobasins.columns:
                hydrobasins[column] = default

        required_columns = ["HYBAS_ID", "DIST_MAIN", "NEXT_DOWN", "geometry"]
        hydrobasins = hydrobasins[required_columns]

    hydrobasins.to_file(output_fl, driver="ESRI Shapefile")


def retrieve_databundle(
    bundles_to_download: list,
    config_bundles: dict,
    hydrobasins_level: int,
    rootpath: str = ".",
    disable_progress: bool = False,
    output_path: str | None = None,
) -> None:
    """
    Retrieve the specified databundles and unzip them.
    Also provides warning messages in case of download failure and logs the successfully downloaded bundles.

    Parameters
    ----------
    bundles_to_download : list
        A list of databundle names to download.
    config_bundles : dict
        A dictionary containing the configuration for each databundle.
    hydrobasins_level : int
        The level of hydrobasins to retrieve.
    rootpath : str
        The root path for the downloaded files.
    disable_progress : bool
        Whether to disable the progress bar.
    output_path : str, optional
        Snakemake rule output path. When set, cutout bundles unpack to its
        parent directory (supports ``shared_cutouts: false``).

    Returns
    -------
    None
        The function downloads and unzips the databundles and does not return anything.
    """

    logger.warning("DISCLAIMER LICENSES: the use of PyPSA-Earth is conditioned \n \
        to the acceptance of its multiple licenses.\n \
        The use of the code automatically implies that you accept all the licenses.\n \
        See our documentation for more information. \n \
        Link: https://pypsa-earth.readthedocs.io/en/latest/introduction.html#licence")

    logger.info("Bundles to be downloaded:\n\t" + "\n\t".join(bundles_to_download))

    if output_path:
        for b_name in bundles_to_download:
            if config_bundles[b_name]["category"] == "cutouts":
                config_bundles[b_name]["destination"] = os.path.dirname(output_path)

    hydrobasin_bundles = [
        b_name for b_name in bundles_to_download if "hydrobasins" in b_name
    ]
    if len(hydrobasin_bundles) > 0:
        if config_bundles[hydrobasin_bundles[0]].get("tutorial", False) is not True:
            config_bundles[hydrobasin_bundles[0]]["level_code"] = hydrobasins_level

    # initialize downloaded and missing bundles
    downloaded_bundles = []
    max_attempts = 3

    # download the selected bundles
    for b_name in bundles_to_download:
        host_list = config_bundles[b_name]["urls"]

        downloaded_bundle = False

        # loop all hosts until data is successfully downloaded
        for host in host_list:
            logger.info(f"Downloading bundle {b_name} - Host {host}")

            try:
                download_and_unzip = globals()[f"download_and_unzip_{host}"]
            except KeyError:
                logger.warning(f"No download function available for host {host}")
                continue

            for attempt in range(1, max_attempts + 1):
                try:
                    downloaded_bundle = download_and_unzip(
                        config_bundles[b_name],
                        rootpath,
                        disable_progress=disable_progress,
                    )
                except Exception as exc:
                    logger.warning(
                        f"Error in downloading bundle {b_name} - host {host} "
                        f"(attempt {attempt}/{max_attempts}): {exc}"
                    )
                    downloaded_bundle = False

                if downloaded_bundle:
                    break

                if attempt < max_attempts:
                    logger.info(
                        f"Retrying bundle {b_name} - host {host} "
                        f"(attempt {attempt + 1}/{max_attempts})"
                    )
                    time.sleep(10 * attempt)

            if downloaded_bundle:
                downloaded_bundles.append(b_name)
                break

        if not downloaded_bundle:
            logger.error(f"Bundle {b_name} cannot be downloaded")

    if len(hydrobasin_bundles) > 0:
        if config_bundles[hydrobasin_bundles[0]].get("tutorial", False) is not True:
            logger.info("Merging regional hydrobasins files into a global shapefile")
            merge_hydrobasins_shape(
                config_bundles[hydrobasin_bundles[0]], hydrobasins_level
            )
        else:
            logger.info("Transforming geoglows hydrobasins into atlite format")
            normalise_hydrobasins(config_bundles[hydrobasin_bundles[0]])

    # log the downloaded and missing bundles
    logger.info(
        "Bundle successfully loaded and unzipped:\n\t" + "\n\t".join(downloaded_bundles)
    )

    missing_bundles = set(bundles_to_download) - set(downloaded_bundles)
    if missing_bundles:
        raise RuntimeError(
            "Databundle retrieval was incomplete. The following bundles could not be downloaded:\n\t"
            + "\n\t".join(list(missing_bundles))
            + "\n"
            "Retry or run `python scripts/non_workflow/databundle_cli.py` for inspection."
        )


def check_retrieved_cutout_match(snakemake: Snakemake) -> None:
    """
    Validate that the retrieved cutout spatially matches the region.

    Parameters
    ----------
    snakemake : snakemake.io.Snakemake
        Snakemake object containing input and output file paths.

    Returns
    -------
    None
        The function checks if the retrieved cutout matches the region and logs the result.
    """
    import atlite
    from build_renewable_profiles import check_cutout_match

    cutout = atlite.Cutout(snakemake.output[0])

    onshore = gpd.read_file(snakemake.input.onshore_shapes)
    offshore = gpd.read_file(snakemake.input.offshore_shapes)
    regions = pd.concat([onshore, offshore])

    check_cutout_match(cutout, regions)
    logger.info("Retrieved cutout successfully matches the region")


def debug_using_databundle_cli(snakemake: Snakemake) -> None:
    """
    Checks if all Snakemake output files exist (ignoring "data/landcover") and exit if they do.
    If any outputs are missing, the function reroutes execution to a command-line interface script
    for debugging.

    Parameters
    ----------
    snakemake : snakemake.io.Snakemake
        Snakemake object containing output file paths.

    Returns
    -------
    None
        The function checks for the existence of output files and reroutes to a CLI script if any are missing.
    """
    if all(
        os.path.isfile(path) or path == "data/landcover" for path in snakemake.output
    ):
        return

    snakemake_rule = {
        "rulename": snakemake.rule,
        "params": {key: value for key, value in snakemake.params.items()},
        **{key: value for key, value in snakemake.wildcards.items()},
    }

    with open("logs/databundle_cli.yaml", "w") as f:
        yaml.dump(snakemake_rule, f)

    os.system("python scripts/non_workflow/databundle_cli.py")


if __name__ == "__main__":
    if "snakemake" not in globals():

        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "retrieve_cutout", cutout="cutout-era5-2013-tutorial"
        )

    # TODO Make logging compatible with progressbar (see PR #102, PyPSA-Eur)
    configure_logging(snakemake)

    rootpath = "."
    # tutorial = snakemake.params.tutorial
    # countries = snakemake.params.countries
    # logger.info(f"Retrieving data for {len(countries)} countries.")

    # load enable configuration
    config_enable = snakemake.config["enable"]
    # load databundle configuration
    config_bundles = load_databundle_config(snakemake.config["databundles"])
    disable_progress = not config_enable["progress_bar"]
    hydrobasins_level = snakemake.params["hydrobasins_level"]

    bundles_to_download = snakemake.params["bundles_to_download"]

    retrieve_databundle(
        bundles_to_download,
        config_bundles,
        hydrobasins_level,
        rootpath=rootpath,
        disable_progress=disable_progress,
        output_path=snakemake.output[0],
    )

    if snakemake.input:
        check_retrieved_cutout_match(snakemake)

    # debug_using_databundle_cli(snakemake)
