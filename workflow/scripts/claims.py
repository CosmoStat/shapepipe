"""The claims of a campaign that several machines run together (`shards.claims`).

The machines share one directory of the archive's vault. A machine claims a shard by
creating `<shard>` in it, which the vault lets only one do, with its own name as the
description; when the shard's products are there too, `<shard>.tar`, it adds "done". Its
own node, `machine.<name>`, holds the time it was last seen, or "left". The shards that a
machine has not finished are free once it has left or has not been seen for a day, and one
that failed there at once, whose claim then says "given-up": the next takes one by creating `<shard>-2`, then `-3`, and the highest number holds. Nothing
is deleted, so two that take one at the same moment cannot both have it.
"""

import base64
import datetime
import hashlib
import http.client
import re
import ssl
import subprocess
import tarfile
from pathlib import Path
from urllib.parse import urlsplit
from xml.etree import ElementTree
from xml.sax.saxutils import escape, unescape

VAULT = "https://cadc-west-01.canfar.net/vault"
FILES = "https://ws-cadc.canfar.net/vault/files"
WHOLE = 5 * 2**30  # bytes: the vault refuses a larger file in one request
AWAY = datetime.timedelta(days=1)
GIVEN_UP = "given-up"  # in place of the machine, in the claim of a shard that failed there

_NODE = """<vos:node xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"
 xmlns:vos="http://www.ivoa.net/xml/VOSpace/v2.0" uri="vos://cadc.nrc.ca~vault/{path}"
 xsi:type="vos:ContainerNode"><vos:properties>
 <vos:property uri="ivo://ivoa.net/vospace/core#description">{note}</vos:property>
 </vos:properties><vos:nodes/></vos:node>"""
_TRANSFER = """<vos:transfer xmlns:vos="http://www.ivoa.net/xml/VOSpace/v2.0" version="2.1">
 <vos:target>vos://cadc.nrc.ca~vault/{path}</vos:target>
 <vos:direction>pushToVoSpace</vos:direction>
 <vos:protocol uri="ivo://ivoa.net/vospace/core#httpsput">
 <vos:securityMethod uri="ivo://ivoa.net/sso#tls-with-certificate"/></vos:protocol>
 </vos:transfer>"""


def now():
    return datetime.datetime.now(datetime.timezone.utc)


def notes_of(answer):
    """{name: description} of a node and of those in it."""
    vos = "{http://www.ivoa.net/xml/VOSpace/v2.0}"
    return {node.get("uri").rpartition("/")[2]: prop.text
            for node in ElementTree.fromstring(answer).iter(f"{vos}node")
            for prop in node.findall(f"{vos}properties/{vos}property")
            if prop.get("uri").endswith("#description")}


class Claims:
    """The claims in `folder` of the vault, such as cfis/some/directory, by machine `me`."""

    def __init__(self, folder, me, cert):
        self.folder, self.me, self.cert = folder.strip("/"), me, str(cert)
        self.notes = {}

    def curl(self, *args, body=None):
        """(HTTP status, answer) of one request."""
        out = subprocess.run(
            ["curl", "-sS", "-E", self.cert, "--connect-timeout", "30", "--speed-limit", "1",
             "--speed-time", "900", "-w", "\n%{http_code}", *args,
             *(["-H", "Content-Type: text/xml", "--data-binary", "@-"] if body else [])],
            input=body, capture_output=True, text=True, check=True).stdout
        answer, _, status = out.rpartition("\n")
        return int(status), answer

    def node(self, method, name, note):
        path = f"{self.folder}/{name}".rstrip("/")
        return self.curl("-X", method, f"{VAULT}/nodes/{path}",
                         body=_NODE.format(path=path, note=escape(note)))[0]

    def write(self, name, note):
        """Give a node its description, and make it if it is not there."""
        status = self.node("POST", name, note)
        if status == 404:
            status = self.node("PUT", name, note)
        if status not in (200, 201):
            raise OSError(f"the vault answered {status} to {name}")
        self.notes[name] = note

    def read(self, name=""):
        """{name: description} of a claim, or of all."""
        path = f"{self.folder}/{name}".rstrip("/")
        status, answer = self.curl(f"{VAULT}/nodes/{path}?detail=properties")
        if status != 200:
            raise OSError(f"the vault answered {status} to a reading of {path}")
        return notes_of(answer)

    def seen(self):
        """Say that this machine is here, and read all claims."""
        self.node("PUT", "", "claims of shards, and their products")  # refused if it is there
        self.write(f"machine.{self.me}", now().isoformat(timespec="seconds"))
        self.notes = self.read()

    def leave(self):
        self.write(f"machine.{self.me}", "left")

    def last(self, shard):
        """The number of the shard's last claim, 0 if there is none, its machine, and
        whether that machine finished it."""
        n = 0
        while self.name(shard, n + 1) in self.notes:
            n += 1
        who, _, done = self.notes.get(self.name(shard, n), "").partition(" ")
        return n, who, bool(done)

    def name(self, shard, n=None):
        """The name of the shard's claim of this number, or of its last."""
        n = self.last(shard)[0] if n is None else n
        return shard if n < 2 else f"{shard}-{n}"

    def mine(self, shard):
        return self.last(shard)[1] == self.me

    def done(self, shard):
        return self.last(shard)[2]

    def free(self, shard):
        """Whether nobody has the shard, or a machine that is gone."""
        n, who, done = self.last(shard)
        if done or who == self.me:
            return False
        seen = self.notes.get(f"machine.{who}", "left")
        return n == 0 or seen == "left" or (
            now() - datetime.datetime.fromisoformat(seen) > AWAY)

    def take(self, shard):
        """Claim a free shard. Whether this machine has it now."""
        gone = f"machine.{self.last(shard)[1]}"
        if gone in self.notes:  # it may have come back since the claims were read
            self.notes[gone] = self.read(gone)[gone]
            if not self.free(shard):
                return False
        name = self.name(shard, self.last(shard)[0] + 1)
        status = self.node("PUT", name, self.me)
        if status == 201:
            self.notes[name] = self.me
        elif status == 409:  # another was first, or this machine, whose answer got lost
            self.notes[name] = self.read(name)[name]
        else:
            raise OSError(f"the vault answered {status} to the claim of {name}")
        return self.mine(shard)

    def put_in_parts(self, file, url):
        """Send a file larger than WHOLE, as parts of one transaction, which the vault
        joins when it is committed (minoc/PutTransaction.md in opencadc/storage-inventory)."""
        u = urlsplit(url)
        context = ssl.create_default_context()
        context.load_cert_chain(self.cert)

        def put(expected, body=None, length=0, **headers):
            to = http.client.HTTPSConnection(u.netloc, context=context, timeout=900)
            to.request("PUT", u.path, body, {"Content-Length": str(length)} | {
                f"x-{k.replace('_', '-')}": str(v) for k, v in headers.items()})
            answer = to.getresponse()
            if answer.status != expected:
                raise OSError(f"the vault answered {answer.status} to a part of {file.name}")
            return answer

        size = file.stat().st_size
        answer = put(202, put_txn_op="start", total_length=size)
        transaction = answer.headers["x-put-txn-id"]
        part = int(answer.headers["x-put-segment-maxbytes"])
        with open(file, "rb") as f:
            for start in range(0, size, part):
                end = min(start + part, size)
                blocks = (f.read(min(2**20, end - at)) for at in range(start, end, 2**20))
                put(202, blocks, end - start, put_txn_id=transaction)
        return put(201, put_txn_id=transaction, put_txn_op="commit").status

    def deliver(self, name, products):
        """Put a shard's directory into its claim as `<shard>.tar`, and say it is done."""
        shard = products.name
        path = f"{self.folder}/{name}/{shard}.tar"
        tar = products.with_name(f".{shard}.tar")
        with tarfile.open(tar, "w") as t:
            t.add(products, shard)
        with open(tar, "rb") as f:
            md5 = hashlib.file_digest(f, "md5").hexdigest()
        _, answer = self.curl("-L", f"{VAULT}/synctrans", body=_TRANSFER.format(path=path))
        # The endpoint at ws-cadc takes 6 MB/s, the others a thirtieth of it.
        url = next(unescape(u) for u in re.findall(r"<vos:endpoint>([^<]*)", answer)
                   if "ws-cadc" in u)
        if tar.stat().st_size > WHOLE:
            status = self.put_in_parts(tar, url)
        else:
            status, _ = self.curl("-o", "/dev/null", "-T", str(tar), url)
        tar.unlink()
        _, head = self.curl("-L", "-I", f"{FILES}/{path}")
        digest = base64.b64decode(re.findall(r"(?im)^digest: md5=(\S+)", head)[-1])
        # The vault states an md5 as its 16 bytes, or as text.
        if md5 not in (digest.hex(), digest.decode("latin1")):
            raise OSError(f"{path} came with another md5 (HTTP status {status})")
        self.write(name, f"{self.me} done")
