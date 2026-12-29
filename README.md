# AnchorExtender

Workflow to generate a reference sequence from one anchor sequence to another by using ONT long reads.

# Requirements

Tools
* Minimap2
* Samtools
* Racon

Python libraries
* Pysam

# Usage

```bash
python main.py \\
    --reads READS \\
    --reference REFERENCE \\
    --anchorA ANCHORA \\
    --anchorB ANCHORB \\
    --output_dir OUTPUT_DIR \\
    --direction {forward,reverse} \\
    [--threads THREADS] \\
    [--check_anchors_unique]
```

## Options
```bash
  -h, --help            show this help message and exit
  --reads READS         Input reads (FASTQ/FASTQ.GZ)
  --reference REFERENCE
                        Reference genome (FASTA)
  --anchorA ANCHORA     Anchor A region (Chr:start-end)
  --anchorB ANCHORB     Anchor B region (Chr:start-end)
  --output_dir OUTPUT_DIR
                        Output directory
  --direction {forward,reverse}
                        Extension direction
  --threads THREADS
  --check_anchors_unique
                        Check whether anchors are unique in the reference genome
```
