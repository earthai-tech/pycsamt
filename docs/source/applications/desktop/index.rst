.. _applications-desktop:

Desktop GUI
===========

The pyCSAMT desktop GUI is the local application for interactive CSAMT, AMT,
and MT survey work. It is designed for the day-to-day workflow of loading EDI
data, checking station geometry, inspecting profiles and maps, running QC,
testing corrections, preparing forward and inversion models, exporting figures
and processed EDIs, and documenting the processing chain.

The desktop app uses the same scientific package as the Python API. The GUI
is not a separate science layer; it is an interactive surface over pyCSAMT
loaders, ``Sites`` objects, processing functions, plotting tools, inversion
builders, and export helpers.

.. raw:: html

   <a class="pycsamt-video-card"
      href="https://youtu.be/KVJnxQJ70-0" target="_blank" rel="noopener">
     <span class="pycsamt-video-thumb">
       <img src="https://img.youtube.com/vi/KVJnxQJ70-0/maxresdefault.jpg"
            alt="pyCSAMT Desktop video demo thumbnail" loading="lazy">
       <span class="pycsamt-video-play" aria-hidden="true">
         <svg viewBox="0 0 68 48" xmlns="http://www.w3.org/2000/svg">
           <rect x="0" y="0" width="68" height="48" rx="12"
                 fill="rgba(20,20,20,0.75)"></rect>
           <path d="M27 15l18 9-18 9V15z" fill="#fff"></path>
         </svg>
       </span>
     </span>
     <span class="pycsamt-video-caption">
       <strong>Watch the demo</strong> &mdash; installing pyCSAMT Desktop,
       a tour of its interface, and a complete geophysical workflow from
       EDI loading to processing and models. Opens on YouTube in a new
       tab.
     </span>
   </a>

.. figure:: ../../_static/applications/desktop/desktop-walkthrough.gif
   :alt: Animated tour of the pyCSAMT desktop GUI
   :class: pycsamt-screenshot

   An animated tour of the desktop app: launch the main window, load EDI survey
   lines, inspect the station map and per-station responses, run quality
   control, correct static shift, and build a forward model. Each step is
   documented on the pages below.

A good first pass, in order, is **Overview → Installation → Licensing &
Updates → Loading & Sessions → Workspace → Maps & Profiles → Processing
Workflows → Exports → Troubleshooting**.

.. admonition:: New in pyCSAMT Desktop 2.7
   :class: tip

   Students and researchers get a free one-year licence by entering their
   institutional email after the 30-day trial, and the app announces new
   versions and installs them when you choose. The scientific engine behind
   the studios gains the 2.7 corrections to physics-informed inversion, TEM
   forward modelling and the 3-D research solver. See
   :doc:`licensing_and_updates` and the
   :doc:`2.7.0 release notes </release_notes/v2.7.0>`.

.. toctree::
   :maxdepth: 3
   :class: pycsamt-guide-toc

   overview
   installation
   licensing_and_updates
   loading_and_sessions
   workspace
   maps_and_profiles
   processing_workflows
   exports
   troubleshooting
