#!/usr/bin/env python3
"""
Send a file by email DIRECTLY to the recipient domain's MX over IPv4, bypassing the cluster's
broken postfix queue (ometeotl's postfix relays through smtp.gmail.com over IPv6, which is
unreachable -> ~9800 messages stuck deferred). Recipients @atmosfera.unam.mx are hosted on
Google Workspace (MX = aspmx.l.google.com); Google accepts inbound mail for that domain on
port 25 without auth. We force IPv4 (skip the broken IPv6 path) and use opportunistic TLS
(no cert verification, as MTA-to-MTA delivery does).

Usage:
  /home/esteban/.conda/envs/copernicus/bin/python tools/mail_file.py <file> <to_addr> [subject]

Example:
  python tools/mail_file.py /LUSTRE/HOME/esteban/canyon-mx/docs/figs/20_tracer_run.gif \
         estebanci@atmosfera.unam.mx "canyon_mx: animacion del trazador"

Notes:
 - envelope sender = esteban@<this-host-fqdn>; may land in Spam due to SPF/DMARC since the node
   is not an authorized sender for the domain. It still delivers; check Spam if not in Inbox.
 - MX list is hard-coded for *.unam.mx (Google Workspace). Edit MXS for other domains.
"""
import sys, socket, smtplib, ssl, mimetypes, os

MXS = ["aspmx.l.google.com", "alt1.aspmx.l.google.com", "alt2.aspmx.l.google.com",
       "aspmx2.googlemail.com", "aspmx3.googlemail.com"]


def main():
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(2)
    path = sys.argv[1]; to = sys.argv[2]
    subject = sys.argv[3] if len(sys.argv) > 3 else f"file: {os.path.basename(path)}"
    fqdn = socket.getfqdn() or "ometeotl.atmosfera.unam.mx"
    frm = f"esteban@{fqdn}"

    from email.message import EmailMessage
    msg = EmailMessage()
    msg["From"] = f"canyon_mx pipeline <{frm}>"; msg["To"] = to; msg["Subject"] = subject
    msg.set_content(f"Adjunto: {os.path.basename(path)}\n\n(enviado directo al MX por IPv4, "
                    f"postfix del cluster esta en cola por IPv6 caido)\n")
    ctype, _ = mimetypes.guess_type(path)
    maintype, subtype = (ctype.split("/", 1) if ctype else ("application", "octet-stream"))
    with open(path, "rb") as f:
        msg.add_attachment(f.read(), maintype=maintype, subtype=subtype,
                           filename=os.path.basename(path))

    ip4 = []
    for mx in MXS:
        try:
            for *_, sa in socket.getaddrinfo(mx, 25, socket.AF_INET, socket.SOCK_STREAM):
                ip4.append((mx, sa[0]))
        except Exception as e:
            print("resolve fail", mx, e)
    ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
    for mx, ip in ip4:
        try:
            print(f"-> {mx} [{ip}]:25")
            s = smtplib.SMTP(ip, 25, local_hostname=fqdn, timeout=45); s.ehlo(fqdn)
            if s.has_extn("starttls"):
                s.starttls(context=ctx); s.ehlo(fqdn)
            s.mail(frm); code, resp = s.rcpt(to)
            print("  RCPT", code, resp.decode("replace") if isinstance(resp, bytes) else resp)
            if code not in (250, 251):
                s.quit(); continue
            s.send_message(msg, from_addr=frm, to_addrs=[to]); s.quit()
            print(f"  DELIVERED via {mx} [{ip}]"); sys.exit(0)
        except Exception as e:
            print("  fail:", repr(e))
    print("RESULT: NOT SENT"); sys.exit(1)


if __name__ == "__main__":
    main()
