## colocboost 1.0.11 release comments

This update focuses on LD-free colocalization with summary statistics. It also
improves computational efficiency, reduces memory usage for large-scale
multi-trait analyses, and includes minor bug fixes.

## Source package size

The source tarball for colocboost 1.0.11 is approximately 7.79 MB.
Most of its size comes from six example datasets and the files for 17
vignettes. The archive includes eight original figures so users can rebuild
the vignettes. The same figures are embedded in the self-contained HTML
files so users can read the tutorials offline.

## Installed package size

The check for version 1.0.10 reported an installed size of 7.1 MB,
including 4.1 MB of documentation and 2.0 MB of example data. The local
macOS check for version 1.0.11 reported 7.2 MB.

    * checking installed package size ... NOTE
      installed size is  7.2Mb
      sub-directories of 1Mb or more:
        data   2.0Mb
        doc    4.1Mb

Most of the installed size comes from the self-contained HTML vignettes and
the reduced example datasets they use. The vignettes embed figures that
illustrate multi-trait colocalization events and show how to interpret the
results. The bundled data let users run the examples and tutorials offline.
The bundled datasets and figure files are unchanged from version 1.0.10.
