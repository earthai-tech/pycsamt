.. _applications-desktop-licensing-updates:

Licensing And Updates
=====================

pyCSAMT Desktop is the same software as the Python package: every studio,
solver and export is available from the first launch. Licensing decides only
how long the desktop application keeps opening, and updates decide when a
newer version replaces the one you run. Both are designed so that you stay in
control: nothing is installed, and no key is issued, without an action of
yours.

Trial Period
------------

A fresh installation starts a 30-day trial with every feature enabled, timed
from the first launch. The status of the trial is shown under
**Settings ▸ Preferences ▸ License** and in the **System** tab of the Help
panel (:kbd:`F1`). The trial record is stored with your user settings, not in
the installation folder, so uninstalling and reinstalling does not restart
it.

When the trial ends, pyCSAMT opens a licence panel instead of the main
window. Your projects, sessions and exported files are untouched; the panel
only asks how you want to continue.

.. figure:: ../../_static/applications/desktop/desktop-license-panel.png
   :alt: The licence panel shown when the 30-day trial ends
   :class: pycsamt-screenshot
   :width: 560px

   The licence panel after a successful request for an academic licence: the
   key is on its way to the institutional address and goes into the field at
   the bottom.

Students And Researchers
------------------------

pyCSAMT Desktop is free for teaching and research. In the first section of
the panel, enter your name, your institution and your **institutional
email** -- the address given by your university, school or research
institute -- then click **Email my licence key**.

Within a minute you receive an email from pyCSAMT with a licence key valid
for **one year**. Copy the key, paste it into the **License key** field at the
bottom of the panel and click **Activate**; the main window opens at once.
The same field is available at any time under **Settings ▸ Preferences ▸
License**, so you can also activate a key on another day or another
computer of your own.

The licence service accepts addresses from the open list of world
universities, from academic domains such as ``.edu``, ``.edu.cn``,
``.ac.uk`` or ``.ac.ci``, from domains that name a university (for
example ``univ-…``), and from institutions added by the maintainers when
the public list misses them. Personal mail providers (Gmail, Outlook, Yahoo,
QQ and similar) are refused, because the institutional address is what shows
that the licence is used for academic work. A few practical points:

* The key goes only to the address you typed; receiving it is the proof that
  the address is yours. If it does not arrive within a few minutes, check
  your spam folder.
* Asking again with the same address within the year sends the **same** key
  again (at most once a day). A new key is issued after the year has run
  out, which is how the licence is renewed.
* If your institution's domain is not recognised, the panel says so and
  points you to the route below; nothing is sent.

No Institutional Email
----------------------

If you have no institutional address, or yours is not recognised, click
**Email the author…** in the second section. Your email program opens a
message to the author with your name, institution and pyCSAMT version
already filled in; add a line on how you intend to use pyCSAMT and send it.
You receive a licence key **within 48 hours**, which you activate in the
same field.

Activation Works Offline
------------------------

A licence key is a signed text string. pyCSAMT checks its signature locally
against a public key built into the application, so activation and every
later start-up work without an internet connection. Only the optional request
for an academic key and the optional update check use the network, and only
when they run. A key cannot be edited: changing any character breaks its
signature and the key is refused.

When a licence expires, the licence panel appears again at the next start,
with the same two routes to a new key.

Updates
-------

pyCSAMT checks for a newer release at most once a day, a few seconds after
start-up and in the background, so it never delays your work. When one is
available, a green **⬆ Update to X.Y.Z** button appears at the right of the
status bar. Nothing else happens until you click it.

.. figure:: ../../_static/applications/desktop/desktop-update-ready.png
   :alt: The update dialog with the downloaded installer ready to install
   :class: pycsamt-screenshot
   :width: 560px

   The update dialog after the download: the release notes, and the choice
   between installing now or when you quit.

The update dialog shows the release notes of the new version and offers:

**Download**
   The installer downloads in the background while you keep working, and is
   verified against the checksum file published with the release. A file
   that does not match is deleted.

**Restart and install now**
   pyCSAMT asks you to save your work, then closes through its usual quit
   dialog -- which still warns about unsaved survey edits -- installs the new
   version and starts it again. If you cancel the quit, nothing is
   installed.

**Install when I quit**
   The update waits until you close pyCSAMT yourself, then installs; the new
   version is there at the next start. This is the least disruptive choice
   during a working session.

**Remind me later** / **Skip this version**
   Close the dialog, or stop being reminded about this particular release.

Installing an update keeps your licence, trial record, preferences and
sessions, which live in your user settings. To check by hand, use
**Settings ▸ Check for Updates…**; to stop the daily check, clear
**Settings ▸ Check for Updates Automatically**. Administrators can disable
the check for every user by setting the environment variable
``PYCSAMT_NO_UPDATE_CHECK=1``.

Only the installer builds for Windows and Linux replace themselves. A
pyCSAMT installed with ``pip`` or from source is updated the usual way,
``pip install -U pycsamt``; the update dialog says so and links to the
release page.

Privacy
-------

The update check sends one anonymous request to GitHub's public release
service. An academic-licence request sends the name, institution, email
address and pyCSAMT version you entered to the pyCSAMT licence service, which
uses them to address the key and keeps them with the issued key to limit
repeated requests. pyCSAMT does not collect usage data and sends nothing
else.
