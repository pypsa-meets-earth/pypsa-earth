Sector-Coupled Configuration
============================

To enable sector-coupled modeling in PyPSA-Earth, configure the ``sector``
section in ``config.yaml``:

.. code-block:: yaml

   sector:
     enable: true
     co2_sequestration_potential: 200
     heat_pump_sink_T: 55.0

Then run the Snakemake workflow targeting ``solve_sector_networks``:

.. code-block:: bash

   snakemake -jall solve_sector_networks
