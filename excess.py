# THIS SAYS LOOK AT THE ENTRY SEQID AND DELETE ITS 8TH ENTRY
# CAN INSTEAD USE .pop instead of del THIS POPS IT OUT, like cut and paste, it removes it and can then store it elsewhere
seqid = "NC_001526.4"
del seqid2features[seqid][7]

seqid2features_str = {
    seqid: [str(f) for f in features]
    for seqid, features in seqid2features.items()
}
with open("hpv16_cds_features.txt", "w") as f:
    json.dump(seqid2features_str, f, indent=2)

# Flatten the dictionary so everything is a string GENES
seqid2featuresGenes_str = {
    seqid: [str(f) for f in features]
    for seqid, features in seqid2featuresGene.items()
}
with open("hpv16_gene_features.txt", "w") as f:
    json.dump(seqid2featuresGenes_str, f, indent=2)

seqid2featuresGenes_str = {
    seqid: [str(f) for f in features]
    for seqid, features in seqid2featuresGene.items()
}
with open("hpv16_gene_features.txt", "w") as f:
    json.dump(seqid2featuresGenes_str, f, indent=2)
