.. _publishing-tutorial:

Publishing to the Tool Shed
===========================

Now that the tool is working and useful - it is time to publish it to the Tool
Shed. The `Galaxy Tool Shed`_ (referred to colloquially in Planemo as the
"shed") can store Galaxy tools, dependency definitions, and workflows among
other Galaxy artifacts. Shed's goal is to make it easy for any Galaxy to install these.

Configuring a Tool Shed Account
-------------------------------

Create an account on the `Test Tool Shed <https://testtoolshed.g2.bx.psu.edu/>`__
and follow the :ref:`publishing guide <shed>` to configure its credentials in
``~/.planemo.yml``.

Creating a Repository
---------------------

Planemo can be used to publish "repositories" to the Tool Shed. A
single GitHub repository or locally managed directory of tools may correspond
to any number of Tool Shed repositories. Planemo maps files to Tool Shed
repositories using a special file called ``.shed.yml``.

From a directory containing tools the ``shed_init``
`command <http://planemo.readthedocs.org/en/latest/commands.html#shed-init-command>`__
can be used to bootstrap a new ``.shed.yml`` file. Replace
``your_username`` with your Test Tool Shed username.

::

    $ planemo shed_init --name=seqtk_seq \
                        --owner=your_username \
                        --description=seqtk_seq \
                        --long_description="Tool that converts FASTQ to FASTA files using seqtk" \
                        --category="Fastq Manipulation"

The resulting ``.shed.yml`` file will look something like this:

.. code-block:: yaml

  categories: [Fastq Manipulation]
  description: seqtk_seq
  long_description: Tool that converts FASTQ to FASTA files using seqtk
  name: seqtk_seq
  owner: your_username

There is not a lot of magic happening here, this file could easily be created
directly with a text editor - but the command has a ``--help`` to assist you
and does some very basic validation. More information on ``.shed.yml``
can be found as part of the IUC's `best practice documentation
<http://galaxy-iuc-standards.readthedocs.org/en/latest/best_practices/shed_yml.html>`__.

This configuration file and shed artifacts can be quickly linted using the following command.

::

    $ planemo shed_lint --tools

To create a repository from ``.shed.yml`` and upload the tool to the Test Tool
Shed, run::

    $ planemo shed_create --shed_target testtoolshed

You can now view the repository on the Test Tool Shed.

Updating a Repository
---------------------

In order to push further changes in your local tool development directory
to the shed you would run the ``shed_update`` command as follows.
::

    $ planemo shed_update --shed_target testtoolshed

Serving a Tool from Shed
------------------------

Once tools (and possible required dependency files) have been published,
the whole thing can be automatically installed and the tool served in local
Galaxy using this command.

::

    $ planemo shed_serve --shed_target testtoolshed

.. image:: images/seqtk_in_galaxy.png
   :alt: seqtk tool loaded in Galaxy

.. note:: During this tutorial we did not "teach" Galaxy how to obtain
  the seqtk software so our tool (and thus Galaxy) just expects the command
  ``seqtk`` to be available. The seqtk software here is a so called ``dependency``
  of our tool and in order for our tool to be fully installable we need to
  create a "recipe" for Galaxy so it knows how to obtain it. This is covered
  in other sections of this documentation as well as on the
  `wiki <https://wiki.galaxyproject.org/ToolShedToolFeatures>`__.

Main Tool Shed
--------------

Once your artifacts are ready for publication to the Main Tool Shed, the
following command creates a repository there and populates it with your contents.

::

    $ planemo shed_create --shed_target toolshed

See the :ref:`publishing guide <shed>` to configure your Main Tool Shed
credentials before running this command.

.. _Galaxy Tool Shed: https://toolshed.g2.bx.psu.edu/
.. _Tool Shed Wiki: https://wiki.galaxyproject.org/ToolShed
.. _package definition: https://wiki.galaxyproject.org/PackageRecipes
.. _`tools-iuc`: https://github.com/galaxyproject/tools-iuc
