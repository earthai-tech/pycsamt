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
window. Your projects, sessions and exported files are untouched. The panel
first asks which situation fits you and then shows only the step for that
answer: an institutional email, no institutional email, or a key you already
have. **← Back** returns to the choice at any time.

.. figure:: ../../_static/applications/desktop/desktop-license-panel.png
   :alt: The licence panel asking which of three situations fits the user
   :class: pycsamt-screenshot
   :width: 560px

   The licence panel when the trial ends: one choice, then only the step
   that applies.

One Key Per Computer
--------------------

Every licence works on one computer. pyCSAMT ties it to the computer
through an anonymous identifier that the licence service writes into the
key under its signature; there is nothing to look up or type. An academic
key is tied to the computer that requested it. A key from the author is
tied to the first computer that activates it, which needs an internet
connection once (see below). A key used on another computer is refused,
and copying the settings folder to another computer does not carry the
licence with it.
Reinstalling pyCSAMT and installing operating-system updates keep the
licence; replacing the computer, or reinstalling the operating system from
scratch, needs a new key, requested from the new system.

Students And Researchers
------------------------

pyCSAMT Desktop is free for teaching and research. Choose **I have an
institutional email**, enter your name, your institution and the address
given by your university, school or research institute, then click **Email
my licence key**.

Within a minute you receive an email from pyCSAMT with a licence key valid
for **one year** on this computer, and the panel moves on to the activation
step. Copy the key, click **Paste** and then **Activate**; the main window
opens at once. The same field is available at any time under **Settings ▸
Preferences ▸ License**.

The licence service accepts addresses from the open list of world
universities, from academic domains such as ``.edu``, ``.edu.cn``,
``.ac.uk`` or ``.ac.ci``, from domains that name a university (for
example ``univ-…``), and from institutions added by the maintainers when
the public list misses them. Personal mail providers (Gmail, Outlook, Yahoo,
QQ and similar) are refused, because the institutional address is what shows
that the licence is used for academic work. A few practical points:

.. figure:: ../../_static/applications/desktop/desktop-license-academic.png
   :alt: The academic step with a domain that is not recognised
   :class: pycsamt-screenshot
   :width: 560px

   An address that the service does not recognise as academic. **Request
   from the author instead** opens the author route with the name and
   institution already filled in.

* The key goes only to the address you typed; receiving it is the proof that
  the address is yours. If it does not arrive within a few minutes, check
  your spam folder.
* Asking again from the same computer within the year sends the **same** key
  again (at most once a day). A new key is issued after the year has run
  out, which is how the licence is renewed.
* One address receives keys for at most **two computers a year**: the one
  you started with and one replacement, for example after a computer is lost
  or renewed. A request for a third computer is not answered automatically;
  the panel offers the author route, where the move is arranged by hand.
* If your institution's domain is not recognised, the panel says so and
  offers the author route; nothing is sent.

No Institutional Email
----------------------

Individuals, companies and consultants, and anyone whose institution is not
recognised, choose **I don't have an institutional email**. Enter your name
and organisation, pick the intended use, and click **Open email to the
author**: your email program opens a message to the author with these
details and your pyCSAMT version already filled in. If you use webmail,
**Copy request** places the same message, with the address and subject, on
the clipboard. You receive a key **within 48 hours**; **I received my key
→** leads to the activation step. The first activation of this key
contacts the licence service once to tie it to your computer; activating
it again on the same computer, after a reinstallation for example, gives
the same result. The key can move to one other computer a year, for
example when a computer is replaced.

If the computer is never connected to the internet, tick **This computer
is never connected to the internet** before sending the request. The
message then includes a request code for this computer, and the author
sends a key that activates without a connection.

.. figure:: ../../_static/applications/desktop/desktop-license-author.png
   :alt: The step that prepares a licence request to the author
   :class: pycsamt-screenshot
   :width: 560px

   A request to the author, reached from the academic step: the details
   typed there are kept.

Activation Works Offline
------------------------

A licence key is a signed text string. pyCSAMT checks its signature, and
that it belongs to this computer, locally against a public key built into
the application, so every start-up works without an internet connection.
The network is used only by the request for an academic key, by the first
activation of a key from the author, and by the optional update check, and
only when they run. A key cannot be edited: changing
any character breaks its signature and the key is refused.

When a licence expires, the licence panel appears again at the next start,
with the same choice of routes to a new key.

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
address and pyCSAMT version you entered, with an anonymous computer
identifier, to the pyCSAMT licence service, which uses them to address and
bind the key and keeps them with the issued key to limit repeated requests.
The identifier is a one-way hash: it tells computers apart without revealing
hardware or system identifiers. pyCSAMT does not collect usage data and sends nothing
else.
