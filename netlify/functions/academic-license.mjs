// pyCSAMT Desktop -- academic licence service (Netlify Function).
//
// GET ?domain=<domain> -> {domain, institutional, university_list_size}
//   (a check only: no email is sent, nothing is stored)
// POST {email, name, institution, machine, app_version} ->
//   {status, message} with status one of "sent" | "not_institutional" |
//   "invalid" | "rate_limited" | "limit" | "error".
//
// POST {action: "activate", key, machine, app_version} ->
//   {status, message, key?} with status "activated" (key = the same
//   licence bound to this computer) | "taken" | "invalid" |
//   "rate_limited" | "error".
//
// Keys are bound to one computer: ``machine`` is the app's internal
// Machine ID (XXXX-XXXX-XXXX-XXXX, never displayed to users) and is
// signed into the key, so the key is refused on any other computer.
// Academic keys are bound when they are requested. Keys issued by hand
// (issue_license.py without --machine) are unbound activation keys: the
// app sends them here once, with the Machine ID, and stores the bound
// key returned; users never see or send the ID.
//
// When the address belongs to a university or research institution, the
// function signs a one-year licence key with the Ed25519 private key and
// emails it to that address through Resend. Receiving the email proves
// ownership of the address. The key format is the one verified offline by
// pycsamt/app/desktop/licensing/signing.py:
//   base64url(JSON payload) "." base64url(Ed25519 signature)
// with the payload keys customer, expires, features, issued, machine,
// seats.
//
// Environment variables (Netlify > Site configuration > Environment
// variables; never commit their values):
//   PYCSAMT_LICENSE_PRIVATE_KEY  64 hex chars, the Ed25519 private seed
//                                matching PUBLIC_KEY_HEX in signing.py
//   RESEND_API_KEY               Resend API key
//   LICENSE_FROM                 sender, e.g. "pyCSAMT <licence@pycsamt.org>"
//   LICENSE_NOTIFY               optional address copied (BCC) on every key
//   LICENSE_REPLY_TO             optional address that receives replies
//   LICENSE_EXTRA_DOMAINS        optional comma-separated institutional
//                                domains missing from the public list
//   LICENSE_LOGO_URL             optional logo URL for the email
//
// An activation key binds to at most MACHINES_PER_YEAR computers in 330
// days (the first one and one replacement); activating again on a bound
// computer returns the same bound key.
//
// Limits (Netlify Blobs store "academic-licenses"): one key per computer
// per 330 days (a repeat request from the same computer re-sends that
// key, at most once a day); per address, keys for at most
// MACHINES_PER_YEAR computers in 330 days (the first computer and one
// replacement), beyond which the author decides; 10 requests per IP
// address per hour.

import crypto from "node:crypto";

const DAYS = 365;
const REISSUE_AFTER_DAYS = 330;
const IP_LIMIT_PER_HOUR = 10;
const MACHINES_PER_YEAR = 2;
const MACHINE_RE = /^[0-9A-F]{4}(-[0-9A-F]{4}){3}$/;
const UNIVERSITY_LIST_URL =
  "https://raw.githubusercontent.com/Hipo/university-domains-list/master/world_universities_and_domains.json";
const DEFAULT_LOGO =
  "https://pycsamt.org/_static/logo/pycsamt-v2-symbol-logo.png";

const FREE_DOMAINS = new Set([
  "gmail.com", "googlemail.com", "outlook.com", "hotmail.com",
  "hotmail.fr", "live.com", "live.fr", "msn.com", "yahoo.com",
  "yahoo.fr", "yahoo.co.uk", "ymail.com", "icloud.com", "me.com",
  "mac.com", "aol.com", "gmx.com", "gmx.de", "gmx.net", "web.de",
  "mail.com", "proton.me", "protonmail.com", "pm.me", "zoho.com",
  "yandex.com", "yandex.ru", "mail.ru", "qq.com", "163.com",
  "126.com", "sina.com", "sohu.com", "foxmail.com", "aliyun.com",
  "naver.com", "daum.net", "orange.fr", "free.fr", "laposte.net",
  "wanadoo.fr", "tutanota.com", "fastmail.com", "hey.com",
]);

// Academic second-level patterns: x.edu, x.edu.cn, x.ac.uk, x.ac.ci ...
const ACADEMIC_PATTERNS = [
  /(^|\.)edu$/,
  /(^|\.)edu\.[a-z]{2}$/,
  /(^|\.)ac\.[a-z]{2}$/,
];

// A label naming a university: univ-xyz.fr, university.example,
// universite-xyz.ci (not merely containing the letters elsewhere).
const UNIVERSITY_LABEL = /^(univ|universit|uni-)/;

// Institutions missing from the public university list. Extend with the
// LICENSE_EXTRA_DOMAINS environment variable (comma-separated domains).
const EXTRA_DOMAINS = new Set([
  "inphb.ci", // Institut National Polytechnique Felix Houphouet-Boigny
]);

function extraDomains() {
  const set = new Set(EXTRA_DOMAINS);
  for (const d of String(process.env.LICENSE_EXTRA_DOMAINS || "").split(",")) {
    const v = d.trim().toLowerCase();
    if (v) set.add(v);
  }
  return set;
}

const EMAIL_RE = /^[A-Za-z0-9._%+'-]+@([A-Za-z0-9-]+\.)+[A-Za-z]{2,}$/;

let universityDomains = null; // cached per function instance

async function loadUniversityDomains() {
  if (universityDomains) return universityDomains;
  try {
    const resp = await fetch(UNIVERSITY_LIST_URL);
    if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
    const list = await resp.json();
    const set = new Set();
    for (const entry of list) {
      for (const d of entry.domains || []) set.add(String(d).toLowerCase());
    }
    universityDomains = set;
  } catch (err) {
    console.error("university list unavailable:", err.message);
    universityDomains = new Set(); // patterns still apply
  }
  return universityDomains;
}

/** True when the domain, or one of its parents, is academic. */
export async function isInstitutional(domain) {
  domain = domain.toLowerCase();
  if (FREE_DOMAINS.has(domain)) return false;
  if (ACADEMIC_PATTERNS.some((re) => re.test(domain))) return true;
  const parts = domain.split(".");
  // Any label but the top-level one may name a university.
  if (parts.slice(0, -1).some((label) => UNIVERSITY_LABEL.test(label))) {
    return true;
  }
  const extra = extraDomains();
  const known = await loadUniversityDomains();
  for (let i = 0; i < parts.length - 1; i++) {
    const suffix = parts.slice(i).join(".");
    if (extra.has(suffix) || known.has(suffix)) return true;
  }
  return false;
}

/** ISO-8601 with microseconds and +00:00, as Python's isoformat(). */
export function pyIso(date) {
  const p = (n, w = 2) => String(n).padStart(w, "0");
  return (
    `${date.getUTCFullYear()}-${p(date.getUTCMonth() + 1)}-` +
    `${p(date.getUTCDate())}T${p(date.getUTCHours())}:` +
    `${p(date.getUTCMinutes())}:${p(date.getUTCSeconds())}.` +
    `${p(date.getUTCMilliseconds() * 1000, 6)}+00:00`
  );
}

const b64urlDecode = (text) =>
  Buffer.from(String(text).replace(/-/g, "+").replace(/_/g, "/"),
              "base64");

function privateKeyFromSeed(seedHex) {
  const seed = Buffer.from(seedHex, "hex");
  if (seed.length !== 32) throw new Error("private key must be 32 bytes");
  // PKCS#8 wrapper for a raw Ed25519 seed.
  const der = Buffer.concat([
    Buffer.from("302e020100300506032b657004220420", "hex"), seed,
  ]);
  return crypto.createPrivateKey({ key: der, format: "der",
                                   type: "pkcs8" });
}

/** Payload of a key signed with this seed's keypair, or null. */
export function verifyLicense(key, seedHex) {
  const parts = String(key || "").trim().split(".");
  if (parts.length !== 2) return null;
  try {
    const payloadBytes = b64urlDecode(parts[0]);
    const signature = b64urlDecode(parts[1]);
    const pub = crypto.createPublicKey(privateKeyFromSeed(seedHex));
    if (!crypto.verify(null, payloadBytes, pub, signature)) return null;
    return JSON.parse(payloadBytes.toString("utf-8"));
  } catch {
    return null;
  }
}

/** What to do when an activation key is activated on `machine`:
 * "same" (already bound here), "bind", or "taken" (bound to
 * MACHINES_PER_YEAR other computers within REISSUE_AFTER_DAYS). */
export function decideActivation(record, machine, now = new Date()) {
  const binds = (record && record.binds) || {};
  if (binds[machine]) return { action: "same" };
  const count = Object.values(binds).filter(
    (b) => (now - new Date(b.bound)) / 86400000 < REISSUE_AFTER_DAYS,
  ).length;
  if (count >= MACHINES_PER_YEAR) return { action: "taken", count };
  return { action: "bind" };
}

const b64url = (buf) =>
  Buffer.from(buf).toString("base64").replace(/\+/g, "-")
    .replace(/\//g, "_").replace(/=+$/, "");

/** Sign a licence exactly like tools/issue_license.py does. */
export function signLicense(customer, issued, expires, seedHex,
                            features = ["academic"], machine = null) {
  // Keys in sorted order, compact separators: the same bytes as
  // json.dumps(payload, sort_keys=True, separators=(",", ":")).
  // "machine" is omitted for unbound keys, as in signing.py.
  const fields = {
    customer,
    expires: expires ? pyIso(expires) : null,
    features,
    issued: pyIso(issued),
  };
  if (machine) fields.machine = String(machine).trim().toUpperCase();
  fields.seats = 1;
  const payload = JSON.stringify(fields);
  const key = privateKeyFromSeed(seedHex);
  const payloadBytes = Buffer.from(payload, "utf-8");
  const signature = crypto.sign(null, payloadBytes, key);
  return `${b64url(payloadBytes)}.${b64url(signature)}`;
}

const escapeHtml = (s) =>
  String(s).replace(/[&<>"']/g, (c) => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;",
  })[c]);

function emailHtml({ name, institution, key, expires, logo }) {
  const until = expires.toISOString().slice(0, 10);
  return `<!doctype html><html><body style="margin:0;background:#f4f6fa;
font-family:Segoe UI,Helvetica,Arial,sans-serif;color:#1f2937">
<table role="presentation" width="100%" cellpadding="0" cellspacing="0">
<tr><td align="center" style="padding:28px 12px">
<table role="presentation" width="560" cellpadding="0" cellspacing="0"
 style="background:#ffffff;border-radius:12px;overflow:hidden">
<tr><td style="background:#0f2a5c;padding:22px;text-align:center">
<img src="${escapeHtml(logo)}" alt="pyCSAMT" height="56"></td></tr>
<tr><td style="padding:26px 30px">
<h1 style="font-size:20px;margin:0 0 12px">Your pyCSAMT Desktop licence</h1>
<p>Dear ${escapeHtml(name)},</p>
<p>Thank you for using pyCSAMT at ${escapeHtml(institution)}. Here is your
free academic licence key, valid until <b>${until}</b>:</p>
<p style="margin:0 0 4px;font-size:12px;color:#6b7280">Click or tap the
key once to select all of it, then copy it.</p>
<div style="font-family:Consolas,Menlo,monospace;font-size:12px;
background:#f1f5f9;border:1px solid #d9e2ec;border-radius:8px;padding:12px;
word-break:break-all;user-select:all;-webkit-user-select:all;
-moz-user-select:all;cursor:text">${escapeHtml(key)}</div>
<p><b>To activate:</b> open pyCSAMT Desktop, click <i>Paste</i> next to the
licence field (shown when the trial ends, or under Settings &rsaquo;
License) and click <i>Activate</i>.</p>
<p style="color:#6b7280;font-size:13px">This key works only on the
computer that requested it. For another computer, request a key from the app on that
computer. When the key expires, request a new one with the same
institutional address. If you did not ask for this key, you can ignore
this email.</p>
<p style="margin-top:22px">The pyCSAMT team<br>
<a href="https://pycsamt.org">pycsamt.org</a></p>
</td></tr></table></td></tr></table></body></html>`;
}

function emailText({ name, key, expires }) {
  return [
    `Dear ${name},`, "",
    `Your free academic pyCSAMT Desktop licence key, valid until ` +
      `${expires.toISOString().slice(0, 10)}:`, "", key, "",
    "Open pyCSAMT Desktop, paste the key into the licence field " +
      "(Settings > License) and click Activate.", "",
    "The key works only on the computer that requested it.", "",
    "The pyCSAMT team - https://pycsamt.org",
  ].join("\n");
}

async function sendEmail({ to, name, institution, key, expires }) {
  const body = {
    from: process.env.LICENSE_FROM,
    to: [to],
    subject: "Your pyCSAMT Desktop academic licence",
    html: emailHtml({ name, institution, key, expires,
                      logo: process.env.LICENSE_LOGO_URL || DEFAULT_LOGO }),
    text: emailText({ name, key, expires }),
  };
  if (process.env.LICENSE_NOTIFY) body.bcc = [process.env.LICENSE_NOTIFY];
  if (process.env.LICENSE_REPLY_TO) {
    body.reply_to = process.env.LICENSE_REPLY_TO;
  }
  const resp = await fetch("https://api.resend.com/emails", {
    method: "POST",
    headers: {
      Authorization: `Bearer ${process.env.RESEND_API_KEY}`,
      "Content-Type": "application/json",
    },
    body: JSON.stringify(body),
  });
  if (!resp.ok) {
    throw new Error(`Resend HTTP ${resp.status}: ${await resp.text()}`);
  }
}

/** Record shape {name, institution, machines: {id: {...}}}; records
 * written before machine binding (one unbound key) become machine
 * "UNBOUND", which still counts towards the per-address limit. */
export function upgradeRecord(record) {
  if (!record) return { machines: {} };
  if (record.machines) return record;
  const { key, issued, expires, lastSent, app_version, name,
          institution } = record;
  return {
    name, institution,
    machines: key ? { UNBOUND: { key, issued, expires, lastSent,
                                 app_version } } : {},
  };
}

/** What to do for a request from `machine`: "resend" its key,
 * "rate_limited" (resent less than a day ago), "issue" a new key, or
 * "limit" (MACHINES_PER_YEAR other computers already have a key). */
export function decideIssue(record, machine, now = new Date()) {
  const recent = (iso) =>
    (now - new Date(iso)) / 86400000 < REISSUE_AFTER_DAYS;
  const current = record.machines[machine];
  if (current && recent(current.issued)) {
    if (current.lastSent &&
        (now - new Date(current.lastSent)) / 3600000 < 24) {
      return { action: "rate_limited" };
    }
    return { action: "resend" };
  }
  const count = Object.entries(record.machines).filter(
    ([id, m]) => id !== machine && recent(m.issued)).length;
  if (count >= MACHINES_PER_YEAR) return { action: "limit", count };
  return { action: "issue" };
}

async function countRequest(store, context, now) {
  const ip = context.ip || "unknown";
  const hourKey = `ip/${ip}/${now.toISOString().slice(0, 13)}`;
  const count = Number((await store.get(hourKey)) || 0);
  if (count >= IP_LIMIT_PER_HOUR) return false;
  await store.set(hourKey, String(count + 1));
  return true;
}

/** Bind an activation key to the requesting computer. */
async function activate(data, context) {
  const machine = String(data.machine || "").trim().toUpperCase();
  const seed = process.env.PYCSAMT_LICENSE_PRIVATE_KEY;
  const payload = verifyLicense(data.key, seed);
  if (!MACHINE_RE.test(machine) || !payload) {
    return reply("invalid",
      "This licence key is not valid. Copy the whole key again.", 400);
  }
  const now = new Date();
  if (payload.expires && new Date(payload.expires) <= now) {
    return reply("invalid", "This licence key has expired.", 400);
  }
  if (payload.machine) {
    // Already bound: nothing to activate online.
    return reply("invalid",
      "This key was issued for another computer. Request a key from " +
      "this computer.", 400);
  }
  const { getStore } = await import("@netlify/blobs");
  const store = getStore("academic-licenses");
  if (!(await countRequest(store, context, now))) {
    return reply("rate_limited", "Too many requests. Try again in an hour.",
                 429);
  }
  const id = crypto.createHash("sha256").update(String(data.key).trim())
    .digest("hex");
  const recordKey = `activation/${id}`;
  const record = (await store.get(recordKey, { type: "json" })) ||
    { customer: payload.customer, binds: {} };
  const decision = decideActivation(record, machine, now);
  if (decision.action === "taken") {
    return reply("taken",
      `This key is already active on ${decision.count} computers. ` +
      "Ask the author to move it to this computer.");
  }
  let bound;
  if (decision.action === "same") {
    bound = record.binds[machine].key;
  } else {
    bound = signLicense(
      payload.customer, now,
      payload.expires ? new Date(payload.expires) : null, seed,
      payload.features || [], machine,
    );
    record.binds[machine] = {
      key: bound,
      bound: now.toISOString(),
      app_version: String(data.app_version || "").slice(0, 32),
    };
    await store.setJSON(recordKey, record);
  }
  return new Response(JSON.stringify({
    status: "activated", key: bound, message: "Licence activated.",
  }), { headers: { "Content-Type": "application/json" } });
}

const reply = (status, message, code = 200) =>
  new Response(JSON.stringify({ status, message }), {
    status: code,
    headers: { "Content-Type": "application/json" },
  });

const MANUAL =
  "Request a key from the author from the app (\"No institutional " +
  "email?\"); you will receive one within 48 hours.";

export default async (req, context) => {
  // GET ?domain=example.edu: check a domain only (no email, no storage).
  if (req.method === "GET") {
    const domain = new URL(req.url).searchParams.get("domain");
    if (!domain) return reply("invalid", "Use POST.", 405);
    const d = String(domain).trim().toLowerCase().replace(/^.*@/, "");
    const ok = await isInstitutional(d);
    await loadUniversityDomains();
    return new Response(JSON.stringify({
      domain: d,
      institutional: ok,
      university_list_size: universityDomains ? universityDomains.size : 0,
    }), { headers: { "Content-Type": "application/json" } });
  }
  if (req.method !== "POST") return reply("invalid", "Use POST.", 405);
  let data;
  try {
    data = await req.json();
  } catch {
    return reply("invalid", "Malformed request.", 400);
  }
  const activating = data && data.action === "activate";
  const needed = activating ? ["PYCSAMT_LICENSE_PRIVATE_KEY"]
    : ["PYCSAMT_LICENSE_PRIVATE_KEY", "RESEND_API_KEY", "LICENSE_FROM"];
  for (const v of needed) {
    if (!process.env[v]) {
      console.error(`missing environment variable ${v}`);
      return reply("error", `The licence service is not configured. ${MANUAL}`,
                   503);
    }
  }
  if (activating) return activate(data, context);
  const email = String(data.email || "").trim().toLowerCase();
  const name = String(data.name || "").trim().slice(0, 120);
  const institution = String(data.institution || "").trim().slice(0, 160);
  const machine = String(data.machine || "").trim().toUpperCase();
  if (!EMAIL_RE.test(email) || !name || !institution) {
    return reply("invalid",
                 "Enter your name, institution and institutional email.", 400);
  }
  if (!MACHINE_RE.test(machine)) {
    return reply("invalid",
      "This version of pyCSAMT Desktop cannot request a key. Update " +
      "pyCSAMT Desktop, then request the key again.", 400);
  }

  // Imported here so the signing helpers above can be tested
  // without the Netlify runtime packages.
  const { getStore } = await import("@netlify/blobs");
  const store = getStore("academic-licenses");
  const now = new Date();

  if (!(await countRequest(store, context, now))) {
    return reply("rate_limited", "Too many requests. Try again in an hour.",
                 429);
  }

  const domain = email.split("@")[1];
  if (!(await isInstitutional(domain))) {
    return reply("not_institutional",
      `${domain} is not recognised as a university or research ` +
      `institution. ${MANUAL}`);
  }

  // One key per computer; per address, at most MACHINES_PER_YEAR
  // computers with a key issued in the last REISSUE_AFTER_DAYS.
  const recordKey = `email/${email}`;
  const record = upgradeRecord(await store.get(recordKey, { type: "json" }));
  const decision = decideIssue(record, machine, now);
  if (decision.action === "rate_limited") {
    return reply("rate_limited",
      `A key for this computer was already sent to ${email} today. ` +
      "Check your inbox and spam folder.", 429);
  }
  if (decision.action === "limit") {
    return reply("limit",
      `${email} already received keys for ${decision.count} computers ` +
      "this year. To move your licence to this computer, request a " +
      "key from the author; you will receive one within 48 hours.");
  }
  let key, expires, issued;
  if (decision.action === "resend") {
    const current = record.machines[machine];
    ({ key, issued } = current);
    expires = new Date(current.expires);
  } else {
    expires = new Date(now.getTime() + DAYS * 86400000);
    issued = now.toISOString();
    key = signLicense(email, now, expires,
                      process.env.PYCSAMT_LICENSE_PRIVATE_KEY,
                      ["academic"], machine);
  }

  try {
    await sendEmail({ to: email, name, institution, key, expires });
  } catch (err) {
    console.error(err.message);
    return reply("error", `The email could not be sent. ${MANUAL}`, 502);
  }
  record.machines[machine] = {
    key,
    issued,
    expires: expires.toISOString(),
    lastSent: now.toISOString(),
    app_version: String(data.app_version || "").slice(0, 32),
  };
  record.name = name;
  record.institution = institution;
  await store.setJSON(recordKey, record);
  return reply("sent",
    `Your licence key was sent to ${email}. Paste it below and click ` +
    "Activate. Check your spam folder if it has not arrived in a few " +
    "minutes.");
};
