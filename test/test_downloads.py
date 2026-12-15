import os
import tempfile
import unittest

from flask import Flask

import app


class VcfDownloadTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name
        with open(os.path.join(self.dir, app.vcf_archive_name("STRdust_hg38")), "wb") as f:
            f.write(b"PK zip content")
        self.datasets = {"STRdust_hg38", "STRdust_t2t"}

    def tearDown(self):
        self.tmp.cleanup()

    def client(self, base_path=None, download_dir="default"):
        server = Flask(__name__)
        directory = self.dir if download_dir == "default" else download_dir
        app.register_vcf_downloads(server, base_path, directory, self.datasets)
        return server.test_client()

    def status(self, client, path):
        with client.get(path) as response:
            return response.status_code

    def test_archive_is_served_as_attachment(self):
        with self.client().get("/downloads/STRdust_hg38.zip") as response:
            self.assertEqual(response.status_code, 200)
            self.assertEqual(response.data, b"PK zip content")
            self.assertIn("attachment", response.headers["Content-Disposition"])
            self.assertIn("pathSTR_STRdust_hg38_good_samples.zip", response.headers["Content-Disposition"])

    def test_route_follows_base_path(self):
        client = self.client(base_path="/sub")
        self.assertEqual(self.status(client, "/sub/downloads/STRdust_hg38.zip"), 200)
        self.assertEqual(self.status(client, "/downloads/STRdust_hg38.zip"), 404)

    def test_missing_archive_is_404(self):
        self.assertEqual(self.status(self.client(), "/downloads/STRdust_t2t.zip"), 404)

    def test_unknown_dataset_is_404(self):
        for path in ["/downloads/LongTR_hg38.zip", "/downloads/..%2F..%2Fetc%2Fpasswd.zip"]:
            self.assertEqual(self.status(self.client(), path), 404, path)

    def test_no_download_dir_is_404(self):
        self.assertEqual(self.status(self.client(download_dir=None), "/downloads/STRdust_hg38.zip"), 404)

    def test_available_archives(self):
        self.assertEqual(app.available_vcf_archives(self.dir, self.datasets), {"STRdust_hg38"})
        self.assertEqual(app.available_vcf_archives(None, self.datasets), set())


if __name__ == "__main__":
    unittest.main()
