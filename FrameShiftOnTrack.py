from pathlib import Path
import os
import re
from pycirclize import Circos
from pycirclize.utils import fetch_genbank_by_accid
from pycirclize.parser import Genbank
from Bio import SeqIO
import matplotlib.pyplot as plt
import pandas
from pprint import pprint
import json

# DATABASE GENBANK METHOD
gbk_fetch_data = fetch_genbank_by_accid("NC_001526.4")
gbk = Genbank(gbk_fetch_data)
sectors = gbk.get_seqid2size()
space = 0 if len(sectors) == 1 else 2
circos = Circos(sectors, space=space)

circos.text(f"NC_001526.4 HPV16", size=12, weight="bold")

seqid2features = gbk.get_seqid2features(feature_type="CDS")
seqid2featuresGene = gbk.get_seqid2features(feature_type="gene")

all_genes = seqid2featuresGene["NC_001526.4"].copy()
seqid = "NC_001526.4"
# del all_genes[4]
# del all_genes[1]
# del all_genes[0]
# Flatten the dictionary so everything is a string GENES
E7_genes = [seqid2featuresGene["NC_001526.4"].pop(7)]
E6_genes = [seqid2featuresGene["NC_001526.4"].pop(6)]
L1_genes = [seqid2featuresGene["NC_001526.4"].pop(5)]
L2_genes = [seqid2featuresGene["NC_001526.4"].pop(4)]
E5_genes = [seqid2featuresGene["NC_001526.4"].pop(3)]
E2_genes = [seqid2featuresGene["NC_001526.4"].pop(2)]
E1_genes = [seqid2featuresGene["NC_001526.4"].pop(1)]
E1E4_genes = [seqid2featuresGene["NC_001526.4"].pop(0)]

SplicedDepth1 = 80
SpliceDepth2 = 90

Overlap1 = 90
Overlap2 = 100

# Initialize tracks for the sectors
for sector in circos.sectors:
    # Setup gene tracks

    E7_track = sector.add_track((100, 110))
    E7_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E7_track.text("", x=sector.start, r=85, size=10, weight="bold")

    E6_track = sector.add_track((100, 110))
    E6_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E6_track.text("", x=sector.start, r=85, size=10, weight="bold")

    L1_track = sector.add_track((Overlap1, Overlap2))
    L1_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    L1_track.text("", x=sector.start, r=85, size=10, weight="bold")

    L2_track = sector.add_track((100, 110))
    L2_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    L2_track.text("", x=sector.start, r=85, size=10, weight="bold")

    E5_track = sector.add_track((100, 110))
    E5_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E5_track.text("", x=sector.start, r=85, size=10, weight="bold")

    E2_track = sector.add_track((Overlap1, Overlap2))
    E2_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E2_track.text("", x=sector.start, r=85, size=10, weight="bold")

    E1_track = sector.add_track((100, 110))
    E1_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E1_track.text("", x=sector.start, r=85, size=10, weight="bold")

    E1E4_track = sector.add_track((SplicedDepth1, SpliceDepth2))
    E1E4_track.axis(fc="lightgrey", ec="none", alpha=0.5)
    E1E4_track.text("", x=sector.start, r=85, size=10, weight="bold")

    featuresE6 = E6_genes
    featuresE7 = E7_genes
    featuresE5 = E5_genes
    featuresE2 = E2_genes
    featuresE1 = E1_genes
    featuresE1E4 = E1E4_genes
    featuresL2 = L2_genes
    featuresL1 = L1_genes

    E6_track.genomic_features(
        featuresE6, plotstyle="arrow", fc="violet", lw=0.5)
    E7_track.genomic_features(
        featuresE7, plotstyle="arrow", fc="violet", lw=0.5)
    E5_track.genomic_features(
        featuresE5, plotstyle="arrow", fc="lightblue", lw=0.5)
    E2_track.genomic_features(
        featuresE2, plotstyle="arrow", fc="orange", lw=0.5)
    E1_track.genomic_features(
        featuresE1, plotstyle="arrow", fc="orange", lw=0.5)
    E1E4_track.genomic_features(
        featuresE1E4, plotstyle="arrow", fc="lightblue", lw=0.5)
    L2_track.genomic_features(
        featuresL2, plotstyle="arrow", fc="lightgrey", lw=0.5)
    L1_track.genomic_features(
        featuresL1, plotstyle="arrow", fc="lightgrey", lw=0.5)

    # Add labels for genes
    for feature in featuresL2:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            L2_track.text(
                gene_name,
                x=label_pos,
                r=105,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresL1:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            L1_track.text(
                gene_name,
                x=label_pos,
                r=96,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE6:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E6_track.text(
                gene_name,
                x=label_pos,
                r=105,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE7:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E7_track.text(
                gene_name,
                x=label_pos,
                r=104.5,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE5:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E5_track.text(
                gene_name,
                x=label_pos,
                r=105,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE2:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E2_track.text(
                gene_name,
                x=label_pos,
                r=95,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE1:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E1_track.text(
                gene_name,
                x=label_pos,
                r=104.5,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )
    for feature in featuresE1E4:
        start = int(feature.location.start)
        end = int(feature.location.end)
        label_pos = (start + end) / 2
        gene_name = feature.qualifiers.get("gene", [None])[0]
        if gene_name is not None:
            E1E4_track.text(
                gene_name,
                x=label_pos,
                r=84,
                size=12,
                orientation="horizontal",
                adjust_rotation=True,
                fontweight="bold"
            )


# Read VCF files
base_folder = Path(
    r"C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated")
vcf_files = list(base_folder.rglob("*trim.annotated.hpv.vcf"))

filtered_vcf_list = [
    f for f in vcf_files
    if not re.search(r"1\b", os.path.basename(f))
]

vcfs_dict = {}
for f in filtered_vcf_list:
    with open(f, "r") as file:
        for i, line in enumerate(file):
            if line.startswith("#CHROM"):
                header_line = i
                break
        df = pandas.read_csv(f, sep="\t", header=header_line)
        vcfs_dict[f] = df

# Group dataframes by patient
vcf_dict_A = {}
vcf_dict_E = {}
vcf_dict_F = {}
vcf_dict_G = {}
vcf_dict_H = {}

for filename, df in vcfs_dict.items():
    patient = os.path.basename(filename)[0]

    if patient == "A":
        vcf_dict_A[filename] = df
    elif patient == "E":
        vcf_dict_E[filename] = df
    elif patient == "F":
        vcf_dict_F[filename] = df
    elif patient == "G":
        vcf_dict_G[filename] = df
    elif patient == "H":
        vcf_dict_H[filename] = df

# ADD VARIANT TRACKS FOR EACH PATIENT GROUP
# Define colors for each patient group
patient_colors = {
    'A': 'red',
    'E': 'blue',
    'F': 'green',
    'G': 'orange',
    'H': 'purple'
}

# Track positioning (depth outside of centre, Radius)
track_positions = {
    'A': (30, 35),
    'E': (40, 45),
    'F': (50, 55),
    'G': (60, 65),
    'H': (70, 75)
}

patient_dicts = {
    'A': vcf_dict_A,
    'E': vcf_dict_E,
    'F': vcf_dict_F,
    'G': vcf_dict_G,
    'H': vcf_dict_H
}

# Add variant tracks for each patient group
for sector in circos.sectors:
    for patient_id, vcf_dict in patient_dicts.items():
        if len(vcf_dict) > 0:  # Only create track if there are samples for this patient
            # Create track for this patient
            variant_track = sector.add_track(track_positions[patient_id])
            variant_track.axis(fc="white", ec="black", lw=0.5)

            # Add patient label to the track (at the start of the sector)
            track_mid = sum(track_positions[patient_id]) / 2
            variant_track.text(
                f"Patient {patient_id}",
                x=sector.start + 6600,  # Offset from start of sector
                r=track_mid,
                size=10,
                color=patient_colors[patient_id],
                weight="bold"
            )

            # Collect all variant positions from all samples of this patient
            variant_positions = []

            for filename, df in vcf_dict.items():
                # Get variant positions from POS column
                if 'POS' in df.columns:
                    positions = df['POS'].tolist()
                    variant_positions.extend(positions)

            # Plot variants as scatter points or lines
            if variant_positions:
                variant_track.scatter(
                    variant_positions,
                    [0.5] * len(variant_positions),  # Middle of track
                    s=20,  # Size of points
                    color=patient_colors[patient_id],
                    alpha=0.7,
                    label=f"Patient {patient_id}"
                )

                # Optionally add vertical lines for each variant
                for pos in variant_positions:
                    variant_track.line(
                        [pos, pos],
                        [0, 1],
                        color=patient_colors[patient_id],
                        alpha=0.3,
                        lw=1
                    )

# Add a dedicated frameshift track (outside all other tracks)
for sector in circos.sectors:
    frameshift_track = sector.add_track((110, 125))
    frameshift_track.axis(fc="white", ec="black", lw=0.5)

    # Add track label
    frameshift_track.text(
        "Frameshifts",
        x=sector.start + 6600,
        r=117.5,
        size=10,
        color="black",
        fontweight="bold"
    )

    # Collect all frameshift mutations from all patients
    for patient_id, vcf_dict in patient_dicts.items():
        if len(vcf_dict) > 0:
            frameshift_positions = []

            for filename, df in vcf_dict.items():
                if 'POS' in df.columns and 'INFO' in df.columns:
                    for idx, row in df.iterrows():
                        info = str(row.get('INFO', ''))
                        if 'frameshift_variant' in info:
                            frameshift_positions.append(row['POS'])

            # Plot frameshifts for this patient
            if frameshift_positions:
                frameshift_track.scatter(
                    frameshift_positions,
                    [0.5] * len(frameshift_positions),
                    s=40,
                    color=patient_colors[patient_id],
                    alpha=0.9,
                    marker='X',
                    label=f"Patient {patient_id} Frameshift"
                )

                # Add vertical lines
                for pos in frameshift_positions:
                    frameshift_track.line(
                        [pos, pos],
                        [0, 1],
                        color=patient_colors[patient_id],
                        alpha=0.5,
                        lw=1.5
                    )

                # Add patient label at each frameshift position
                for pos in frameshift_positions:
                    frameshift_track.text(
                        patient_id,
                        x=pos,
                        r=127,
                        size=8,
                        color=patient_colors[patient_id],
                        fontweight="bold",
                        orientation="vertical",
                        adjust_rotation=False
                    )

# Add legend
plt.legend(loc="upper left", bbox_to_anchor=(1.05, 1), fontsize=8)

circos.savefig("exampleFrTrack.png", dpi=300)
print("Circos plot with variant tracks saved as example02.png")


# Display all variants being plotted
print("\n" + "="*60)
print("VARIANT ANNOTATION SUMMARY")
print("="*60)

for patient_id, vcf_dict in patient_dicts.items():
    if len(vcf_dict) > 0:
        print(f"\n--- Patient {patient_id} ---")
        print(f"Number of samples: {len(vcf_dict)}")

        all_variants = []

        for filename, df in vcf_dict.items():
            print(f"\n  Sample: {filename}")
            if 'POS' in df.columns:
                positions = df['POS'].tolist()
                print(f"    Variants: {len(positions)}")

                # Display each variant with details
                for idx, row in df.iterrows():
                    pos = row['POS']
                    ref = row.get('REF', 'N/A')
                    alt = row.get('ALT', 'N/A')

                    # Optional: include other columns if available
                    gene = row.get('GENE', '')
                    info = str(row.get('INFO', ''))

                    # Check for frameshift
                    is_frameshift = 'frameshift_variant' in info

                    variant_info = f"      {pos}: {ref}>{alt}"
                    if gene:
                        variant_info += f" (Gene: {gene})"
                    if is_frameshift:
                        variant_info += f" [FRAMESHIFT]"

                    print(variant_info)
                    all_variants.append((pos, ref, alt))
            else:
                print(f"    WARNING: No 'POS' column found")

        print(
            f"\n  Total variants for Patient {patient_id}: {len(all_variants)}")

print("\n" + "="*60)
