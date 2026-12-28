==================
Default Parameters
==================

By default, ``jtow.jw()`` searches the current working directory for
``*_uncal.fits`` files and writes results under ``proc_files/``. Run it
from the directory containing your uncalibrated exposures. It does not
download observations. If no files match, it reports the search pattern
before creating any output directories.

To use other paths, set ``rawFileSearch`` and ``outputDir`` in your YAML
parameter file or pass them directly. Relative paths are resolved from
the working directory, even when the YAML file is elsewhere.

.. code-block:: python

   from jtow import jtow

   obs = jtow.jw(directParam={
       'rawFileSearch': 'observations/*_uncal.fits',
       'outputDir': 'results',
   })

Below is the default set of parameters. More description of what they do may be found at
:ref:`the parameter descriptions <parameter-descriptions>` 

.. _default-parameters:

.. literalinclude:: ../jtow/params/default_params.yaml

..   :language: yaml
