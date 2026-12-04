from __future__ import annotations

import argparse
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from wave_pipeline import configuration  # noqa: E402


class WavePipelineTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.read1 = self.root / "read1.fastq"
        self.read2 = self.root / "read2.fastq"
        self.gene_map = self.root / "gene_map.tsv"
        self.index = self.root / "reference.wav2"
        for path in (self.read1, self.read2, self.gene_map, self.index):
            path.write_text("fixture\n", encoding="utf-8")

    def tearDown(self):
        self.temporary.cleanup()

    def args(self, *, hydra_slurm=None, hydra_cpus=None):
        return argparse.Namespace(
            sample_id="sample01",
            read1=self.read1,
            read2=self.read2,
            gene_map=self.gene_map,
            index=self.index,
            output_dir=self.root / "output",
            threads=8,
            min_anchor=8,
            min_unique=1,
            secondary_limit=1,
            min_mapq=20,
            min_free_gb=2.0,
            strandedness="RF",
            skip_cleaning=True,
            exclude_duplicates=False,
            hydra_slurm=hydra_slurm,
            hydra_cpus=hydra_cpus,
        )

    def test_default_runs_wave_splice_preset_without_hydra(self):
        _, commands, mates = configuration(self.args())
        self.assertEqual([name for name, _ in mates], ["read1", "read2"])
        self.assertEqual(len(commands), 2)
        for command in commands:
            self.assertEqual(
                command[:5], ["wave", "align", "-x", str(self.index.resolve()), "-p"]
            )
            self.assertIn("splice:sr", command)
            self.assertNotIn("--hydra-slurm", command)
            self.assertNotIn("--single-pass", command)

    def test_hydra_slurm_uses_single_pass_wave_splice_on_both_mates(self):
        _, commands, _ = configuration(
            self.args(hydra_slurm="str-c[10-11]", hydra_cpus=8)
        )
        for command in commands:
            self.assertIn("splice:sr", command)
            self.assertIn("--single-pass", command)
            self.assertEqual(
                command[command.index("--hydra-slurm") + 1], "str-c[10-11]"
            )
            self.assertEqual(command[command.index("--hydra-cpus") + 1], "8")

    def test_hydra_requires_positive_cpus_per_node(self):
        with self.assertRaisesRegex(ValueError, "requires a positive --hydra-cpus"):
            configuration(self.args(hydra_slurm="str-c[10-11]"))
        with self.assertRaisesRegex(ValueError, "only be used with --hydra-slurm"):
            configuration(self.args(hydra_cpus=8))


if __name__ == "__main__":
    unittest.main()
