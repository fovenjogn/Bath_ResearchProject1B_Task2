# Task 2: Mutation Validation & Variant Calling Pipeline
## Part 1 - Validation Code
### 0. Prepare the environment
Create the `mutation` Conda environment with Python 3.10 and bioinformatics packages:
``` python
!conda create -y -n mutation python=3.10 biopython numpy pandas minimap2 samtools bcftools bedtools matplotlib
```
### 1. Creating Mutations (300 SNPs and 20 small 1-10 bp Indels)
#### 1.1. Reading the Reference Sequence (`input_seq`)
`input_seq()` reads a single-sequence FASTA file, uppercases bases, validates header count and non-empty content, and returns `(ref_id, ref_seq_list, ref_len)`.
```python
import random

def input_seq(fasta_file):
    ref_id = ""
    ref_seq_tmp = []
    header_count = 0
    
    with open (fasta_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            #Get the reference name
            if line.startswith(">"):
                header_count += 1
                if header_count == 1:
                    ref_id = line[1:].split()[0]
                elif header_count > 1:
                    raise ValueError("The reference genome has multiple sequences. Please apply only one for mutation creation")
            #Join the reference sequences and make all characters uppercase
            else:
                ref_seq_tmp.append(line.upper())
    if header_count == 0 or not ref_seq_tmp:
        raise ValueError("The reference genome file is empty.")
        
    #Split each character in sequence
    ref_seq = list("".join(ref_seq_tmp))
    ref_len = len(ref_seq)
    return ref_id, ref_seq, ref_len
````
#### 1.2. Generating Mutations
**How it works:**
- `mutated_sequence()` introduces mutations onto a copy of `ref_seq` with a fixed `seed` for reproducibility of "random" mutations.
- Mutation positions are chosen from `range(avoid_ends, len(mut_seq_template) - avoid_ends - min_mut_gap)` with (`avoid_ends = 100`, `min_mut_gap = 11):
  - Avoiding sequence ends (`avoid_ends = 100`): keeps mutations away from the start and end of the genome to prevent mapping errors caused by reads running off the edges.
  - Minimum spacing (`min_mut_gap` = 11) and indel lengths 1-10 bp (`range(1, min_mut_gap)`): prevents nearby mutations from overlapping or interfering with each other.
  - Excluding non-standard bases (`"N"`): ensures every base in `[pos : pos + min_mut_gap]` is in `{"A", "T", "C", "G"}`.
- Creating indels from right to left (`sorted(indel_pos, reverse = True)`): applying indel at higher coordinates first to avoid shifting indices of upcoming indel sites to the left.
```python
def mutated_sequence(ref_seq, snps, indels, avoid_ends, min_mut_gap, seed):
    #Prepare and set seed
    mut_seq_template = ref_seq.copy()
    mut_list = []
    base = ["A", "T", "C", "G"]
    random.seed(seed)
    
    '''
    Requirements for mutation positions:
    - Avoid nucleotides at 2 ends for mapping later
    - Avoid nucleotides at the mutation's right end so that the longest deletion not overlap SNPs
    - Avoid "N" positions to create mutations
    '''
    mut_region = range(avoid_ends, len(mut_seq_template) - avoid_ends - min_mut_gap)
    appropriate_mut_pos = False
    for attempt in range(1000):
        #Create a list of random mutation positions and sort it
        mut_pos_list = sorted(random.sample(mut_region, snps + indels))
        #If the random list meets requirements, choose
        #If not, create another list
        appropriate_mut_pos_search = True
        #Check each position in the mutation position list
        for i in range(len(mut_pos_list)):
            #In the condition of "i" is not the last in list
            if i < (len(mut_pos_list) - 1):
                #Check distance to the next mutation position
                if mut_pos_list[i + 1] - mut_pos_list[i] < min_mut_gap:
                    appropriate_mut_pos_search = False
            for nucleotide in ref_seq[mut_pos_list[i] : mut_pos_list[i] + min_mut_gap]:
                #Exclude the mutation at "N" in reference genome
                if nucleotide not in base:
                    appropriate_mut_pos_search = False
        if appropriate_mut_pos_search == True:
            appropriate_mut_pos = True
            break
    if appropriate_mut_pos == False:
            raise ValueError("Cannot find valid mutation positions. Try a smaller min_mut_gap or fewer mutations")
    
    #Shuffle the mutation positions list
    random.shuffle(mut_pos_list)
    #Divide into 2 lists for positions of SNPs and indels
    snp_pos = mut_pos_list[:snps]
    indel_pos = mut_pos_list[snps:]
    
    #Create SNPs
    for pos in snp_pos:
        current_base = mut_seq_template[pos]
        alt_base = []
        for nucleotide in base:
            if nucleotide != current_base:
                alt_base.append(nucleotide)
        snp_base = random.choice(alt_base)
        mut_seq_template[pos] = snp_base
        mut_list.append({
            "POS" : pos + 1, 
            "REF" : current_base, 
            "ALT" : snp_base, 
            "TYPE" : "SNPS"})

    #Create Indels (from right to left, so the positions on the left are not shifted)
    for pos in sorted(indel_pos, reverse = True):
        previous_base = mut_seq_template[pos]
        in_or_del = ["Insert", "Delete"]
        random_indel = random.choice(in_or_del)
        random_length = random.choice(range(1, min_mut_gap))
        if random_indel == "Insert":
            insert_bases = []
            for step in range(random_length):
                insert_base = random.choice(base)
                insert_bases.append(insert_base)
            mut_seq_template[pos + 1: pos + 1] = insert_bases
            mut_list.append({
            "POS" : pos + 1, 
            "REF" : previous_base, 
            "ALT" : previous_base + "".join(insert_bases), 
            "TYPE" : "INSERT"})
        if random_indel == "Delete":
            deleted_bases = mut_seq_template[pos + 1 : pos + 1 + random_length]
            del mut_seq_template[pos + 1 : pos + 1 + random_length]
            mut_list.append({
            "POS" : pos + 1,
            "REF" : previous_base + "".join(deleted_bases),
            "ALT" : previous_base,
            "TYPE" : "DELETE"})

    #Sequence after mutation
    mut_seq = mut_seq_template
    
    #Sort mutation list by ascending positions
    mut_pos_only = []
    for mut in mut_list:
        mut_pos_only.append(mut["POS"])
    mut_pos_only.sort()
    sorted_mut_list = []
    for pos in mut_pos_only:
        for mut in mut_list:
            if mut["POS"] == pos:
                sorted_mut_list.append(mut)
    
    return mut_seq, sorted_mut_list
```
#### 1.3. Exporting FASTA
`export_mut_fasta()` writes the mutated sequence as FASTA.
```python
def export_mut_fasta(filename, header, mut_seq_list):
    mut_seq = "".join(mut_seq_list)
    with open(filename, "w") as f:
        f.write(f">{header}\n")
        f.write(f"{mut_seq}\n")
```
#### 1.4. Exporting VCF
`export_mut_vcf()` writes a VCF v4.2 file (with `.` placeholders in `ID`, `QUAL`, `FILTER`, and `INFO` for ground-truth comparison by `POS`, `REF`, and `ALT`).
```python
def export_mut_vcf(filename, ref_id, ref_len, sorted_mut_list):
    with open(filename, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=" + str(ref_id) + ",length=" + str(ref_len) + ">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for mut in sorted_mut_list:
            row = (
                str(ref_id) + "\t"
                + str(mut["POS"]) + "\t.\t"
                + mut["REF"] + "\t"
                + mut["ALT"] + "\t.\t.\t.\n"
            )
            f.write(row)
```
#### Limitation:
- On very short sequences and/or with too many mutations, random sampling attempts can fail and raise `ValueError`.
- In nature, mutations are not constrained to a fixed spacing and overlap, whereas this simulation enforces a minimum gap to avoid overlapping variants.
### 2. Functions Validation (`read_mut_list`, `check_mut_number`, `check_mut_seq`)
Instead of manual inspection, validation is performed by 3 functions:
- `read_mut_list()` parses variant rows from a VCF file and ignores `#` header lines.
- `check_mut_number()` verifies counts of SNPs (`len(ref) == 1`, `len(alt) == 1`, `ref != alt`) and indels (`ref[0] == alt[0]`).
- `check_mut_seq()` steps through `ref_seq` and `mut_seq` with `ref_idx` and `mut_idx` cursors to confirm that flanking segments match identically, `REF` matches the reference slice, `ALT` matches the mutated slice, and the trailing sequence after the last variant matches.
```python
def read_mut_list(vcf_file):
    mutated_list = []
    with open(vcf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            features = line.strip().split("\t")
            mutated_list.append({"CHROM" : features[0], "POS" : int(features[1]), "REF" : features[3], "ALT" : features[4]})
    return mutated_list

def check_mut_number(mutated_list, ref_id, snps_expected, indels_expected):
    snp_count = 0
    indel_count = 0
    errors = []

    for row, mut in enumerate(mutated_list, start = 1):
        #Get "REF" and "ALT" of the created mutations
        ref = mut["REF"]
        alt = mut["ALT"]

        #Count appropriate SNP
        if len(ref) == 1 and len(alt) == 1:
            if ref == alt:
                errors.append(f"At position {mut['POS']}, SNP has NOT been created")
            if ref != alt:
                snp_count += 1

        #Count appropriate Indel
        else:
            if ref[0] != alt[0]:
                errors.append(f"At position {mut['POS']}, REF and ALT have different previous base ({ref[0]} versus {alt[0]})")
            indel_count += 1

            
    if snp_count != snps_expected:
        errors.append(f"Expected {snps_expected} SNPs, but found {snp_count}")
    if indel_count != indels_expected:
        errors.append(f"Expected {indels_expected} indels, but found {indel_count}")

    return snp_count, indel_count, errors

def check_mut_seq(ref_seq, mut_seq, mutated_list):
    errors = []
    ref_idx = 0
    mut_idx = 0

    for row, mut in enumerate(mutated_list, start = 1):
        ref_pos = mut['POS'] - 1
        ref = mut['REF']
        alt = mut['ALT']
        
        unchanged_len = ref_pos - ref_idx
        mut_start = unchanged_len + mut_idx

        #2.3.1. The region before the mutation site should be the same
        if ref_seq[ref_idx:ref_pos] != mut_seq[mut_idx:mut_start]:
            errors.append(f"At position {mut['POS']}, sequence differs before mutation")

        #2.3.2. Reference segment should match "REF" in the vcf file
        actual_ref = "".join(ref_seq[ref_pos : ref_pos + len(ref)])
        if actual_ref != ref:
            errors.append(f"At position {mut['POS']}, REF mismatch (VCF = {ref}, ref_seq={actual_ref})")

        #2.3.3. Alternative segment should match "ALT" in the vcf file
        actual_alt = "".join(mut_seq[mut_start : mut_start + len(alt)])
        if actual_alt != alt:
            errors.append(f"At position {mut['POS']}, ALT mismatch (VCF={alt}, mut_seq={actual_alt})")

        #2.3.4. Move the reference cursor past the REF segment
        ref_idx = ref_pos + len(ref)
        #2.3.5 Move the mutation cursor past the ALT segment
        mut_idx = mut_start + len(alt)

    #2.3.5 The remaining tail after all mutations should be the same
    if ref_seq[ref_idx:] != mut_seq[mut_idx:]:
        errors.append("Sequence differs after the last mutation")

    return errors
```
### 3. Applying Mutation Generation & Validation
Working directory: `/home/jovyan/Foven/Foven.Task2/Mutation`.
#### 3.1. Combine functions to run (`create_test_mutation`)
```python
def create_test_mutation(
    ref_file,
    mut_fasta_file,
    mut_vcf_file,
    mut_header,
    snps,
    indels,
    avoid_ends,
    min_mut_gap,
    seed,
    generate_files):

    #3.1.1. Read the reference sequence from file
    ref_id, ref_seq, ref_len = input_seq(ref_file)
    print ("Reference ID: " + ref_id)

    #3.1.2. Generate mutations and sort the mutation list
    if generate_files == True:
        mut_seq, mut_list = mutated_sequence(
            ref_seq,
            snps,
            indels,
            avoid_ends,
            min_mut_gap,
            seed = seed)
        #3.1.3. Export fasta and vcf files of mutated sequence
        export_mut_fasta(mut_fasta_file, mut_header, mut_seq)
        export_mut_vcf(mut_vcf_file, ref_id, ref_len, mut_list)

    #3.1.4. Input the exported files to validate
    check_ref_id, check_ref_seq, check_ref_len = input_seq(ref_file)
    check_mut_id, check_mut_seq_list, check_mut_len = input_seq(mut_fasta_file)
    mutated_list = read_mut_list(mut_vcf_file)

    #3.1.5. Check the number of mutations and check sequences inside
    snp_count, indel_count, errors_number = check_mut_number(
        mutated_list, check_ref_id, snps, indels)
    errors_seq = check_mut_seq(check_ref_seq, check_mut_seq_list, mutated_list)
    all_errors = errors_number + errors_seq

    #3.1.6. Final result
    if len(all_errors) == 0:    
        print("MUTATION CREATION TEST PASSED")
        return True
    else:
        print(f"TEST FAILED: {len(all_errors)} errors. The first 10 errors:")
        for error in all_errors[:10]:
            print(error)
        return False
```
#### Mutation Generation Runs (`snps = 300`, `indels = 20`, `avoid_ends = 100`, `min_mut_gap = 11`, `seed = 123`)
| Run | Reference FASTA | Output FASTA | Output VCF | Result |
|:--------------|:--------------|:--------------|:--------------|:--------------|
| 3.2 | `1.0.Reference_testing.fasta` | `1.1.Mutation_testing.fasta` | `1.2.Mutation_testing.vcf` | `MUTATION CREATION TEST PASSED` |
| 3.3 | `2.0.NC_037282.1.fasta` | `2.1.Mutation_NC_037282.1.fasta` | `2.2.Mutation_NC_037282.1.vcf` | `MUTATION CREATION TEST PASSED` |
| 3.4 | `3.0.EcoliK12-MG1655.fasta` | `3.1.Mutation_EcoliK12-MG1655.fasta` | `3.2.Mutation_EcoliK12-MG1655.vcf` | `MUTATION CREATION TEST PASSED` |
#### 3.5. How does a failed test look like?
Pairing `2.0.NC_037282.1.fasta` with `1.1.Mutation_testing.fasta` and `1.2.Mutation_testing.vcf` (`generate_files = False`) produces `TEST FAILED: 388 errors`. This verifies that `check_mut_seq()` and `check_mut_number()` catch coordinate and sequence mismatches.
### 4. Simulate 30X Single-End 100 bp Reads
`simulate_reads()` samples random start positions on the mutated genome to generate `read_length = 100` single-end reads at `depth = 30` (total reads = `round((mut_len * depth) / read_length)`) with assumably uniform high-quality scores (`"I" * read_length`) and no base-calling errors, isolating alignment and variant-calling behavior from sequencing noise.
```python
def simulate_reads(mut_fasta_file, read_length, depth, simulate_fastq, seed):
    random.seed(seed)
    #Input mutated genome
    mut_id, mut_seq, mut_len = input_seq(mut_fasta_file)
    mut_genome = "".join(mut_seq)
    #Max start point of reads
    read_max_start = mut_len - read_length
    #Calculate number of reads
    reads_number = round((mut_len*depth)/read_length)
    #Assume all bases in reads are high quality
    base_quality = "I" * read_length
    #Export fastq file with simulated reads:
    with open(simulate_fastq, "w") as f:
        for i in range(reads_number):
            read_start = random.randint(0, read_max_start)
            read_end = read_start + read_length
            read_seq = mut_genome[read_start : read_start + read_length]
            f.write(f"@read_{i}\n{read_seq}\n+\n{base_quality}\n")
    return reads_number
```
### 5. Map with `minimap2`, Process with `samtools`, and Call Variants with `bcftools` (Single-End)
Reads are processed as below:
- Aligned with `minimap2 -a -x sr`
- Filtered with `samtools view -h -F -0x900`
- Sorted into BAM
- Summarized with `samtools flagstat`
- Variants called through `bcftools mpileup` piped to `bcftools call -vc -Ov`
- Index the BAM file by `samtools index`
- Inspection in `samtools tview`
```python
!minimap2 -a -x sr "<ref.fasta>" "<mut_reads.fastq>" | samtools view -h -F 0x900 - | samtools sort -O bam > "<mapped_reads.bam"
!samtools flagstat "<mapped_reads.bam>"
!bcftools mpileup -Ou -f "<ref.fasta>" "<mapped_reads.bam>"  | bcftools call -vc -Ov > "<bcf_out.vcf>"
!samtools index "<mapped_reads.bam>"
#Run this in terminal for better vision
samtools tview "<mapped_reads.bam>" "<ref.fasta>"
```
All three single-end runs on Testing, `NC_037282.1`, and `EcoliK12-MG1655` achieved 100% mapped reads.
### 6. Precision and Recall Evaluation
- Each variant in a VCF is encoded as a `"POS_REF_ALT"` string via `collect_variants()`and compared against the simulated ground-truth VCF in `calculate_precision_recall()`
- Variants present in both VCFs count as true positives (`true_positive`), calls absent from the truth VCF count as false positives (`false_positive`), and truth variants missed by `bcftools` count as false negatives (`false_negative`).
```python
def collect_variants(vcf_file):
    #Apply read_mut_list function to create list from vcf file
    rows = read_mut_list(vcf_file)
    variant_codes = []
    for row in rows:
        pos = row["POS"]
        ref = row["REF"]
        alt = row["ALT"]
        code = f"{pos}_{ref}_{alt}"
        variant_codes.append(code)
    return variant_codes

def calculate_precision_recall(code_vcf, bcf_vcf):
    code_vcf_variants = collect_variants(code_vcf)
    bcf_vcf_variants = collect_variants(bcf_vcf)
    #Count true positives (in both code_vcf and bcf_vcf) and false positives (not in code_vcf but in bcf_vcf)
    true_positive = 0
    false_positive = 0
    for item in bcf_vcf_variants:
        if item in code_vcf_variants:
            true_positive += 1
        if item not in code_vcf_variants:
            false_positive += 1
    #Count false negatives (in code_vcf but not in bcf_vcf)
    false_negative = 0
    for item in code_vcf_variants:
        if item not in bcf_vcf_variants:
            false_negative += 1
    #Calculate precision
    if (true_positive + false_positive) > 0:
        precision = true_positive / (true_positive + false_positive)
    else:
        precision = 0
    #Calculate recall
    if (true_positive + false_negative) > 0:
        recall = true_positive / (true_positive + false_negative)
    else:
        recall = 0.00
    return {
        "Precision" : f"{round(precision * 100, 2)}%",
        "Recall" : f"{round(recall * 100, 2)}%"}
```
#### Variant Calling Results 
| Dataset | Truth VCF | `bcftools` VCF | Precision | Recall |
|:--------------|:--------------|:--------------|:--------------|:--------------|
| Testing | `1.2.Mutation_testing.vcf` | `1.5.testing_bcf.vcf` | `97.16%` | `96.25%` |
| NC_037282.1 | `2.2.Mutation_NC_037282.1.vcf` | `2.5.NC_037282.1_bcf.vcf` | `97.17%` | `96.56%` |
| EcoliK12-MG1655 | `3.2.Mutation_EcoliK12-MG1655.vcf` | `3.5.EcoliK12-MG1655_bcf.vcf` | `97.15%` | `95.94%` |
#### Why Precision and Recall cannot reach 100%?
Indel representation differences may come from:
- Comparing exact `"POS_REF_ALT"` strings without normalizing VCFs first can miss variants that are biologically the same but written differently.
- Filtering thresholds and ploidy assumptions: `bcftools call -vc` uses statistical likelihood thresholds and assumes a diploid genome by default when `--ploidy` is not specified, even though E.coi are haploid, which can cause borderline calls or low-read-support indels to be missed.
------------------------------------------------------------------------
## Part 2 - Pipeline
### 0. Prepare the `snippy` environment
```Python
!conda create -y -n snippy -c conda-forge -c bioconda snippy
import os
import subprocess
```
### 1. Simulate Paired-End Illumina Reads
`simulate_paired_reads()` simulates forward (`R1`) and reverse-complement (`R2`) reads spanning `pair_span = 300` bp at `depth = 30` coverage.
```python
def reverse_complement(seq):
    complement = {"A" : "T", "T" : "A", "C" : "G", "G" : "C"}
    rev_comp_seq = []
    for base in seq.upper():
        rev_comp_seq.append(complement.get(base, "N"))
    rev_comp_seq.reverse()
    rev_comp_seq = "".join(rev_comp_seq)
    return rev_comp_seq

def simulate_paired_reads(mut_fasta_file, read_length, pair_span, depth, r1_fastq, r2_fastq, seed):
    random.seed(seed)
    #Input mutated genome
    mut_id, mut_seq, mut_len = input_seq(mut_fasta_file)
    mut_genome = "".join(mut_seq)
    #Max start point of reads
    read_max_start = mut_len - pair_span
    #Calculate number of reads
    reads_number = round((mut_len*depth)/(2 * read_length))
    #Assume all bases in reads are high quality
    base_quality = "I" * read_length
    #Export fastq file with simulated paired-end reads:
    with open(r1_fastq, "w") as f1, open(r2_fastq, "w") as f2:
        for i in range(reads_number):
            read_start = random.randint(0, read_max_start)
            read_end = read_start + pair_span
            r1_seq = mut_genome[read_start : read_start + read_length]
            r2_seq = reverse_complement(mut_genome[(read_end - read_length) : read_end])
            f1.write(f"@read_{i}/1\n{r1_seq}\n+\n{base_quality}\n")
            f2.write(f"@read_{i}/2\n{r2_seq}\n+\n{base_quality}\n")
    return reads_number
```
### 2. Map Reads and Call Variants
- About the input of `map_call_variants()`, it can support both single-end (`r2_fq = None`) and paired-end (`r1_fq` and `r2_fq`) sequencing reads.
- Reads are aligned by `minimap2 -a -x sr`, filtered with `-F 0x900`, sorted and indexed
- `bcftools` generates pileups and calls variants using `bcftools mpileup | bcftools call -vc -Ov`.
- `snippy` is run inside the `snippy` Conda environment to output `snps.vcf`.
```python
def map_call_variants(ref_fasta, r1_fq, bam_filename, bcf_vcf_filename, snippy_dir, flagstat_filename, r2_fq = None):
    ref_abs = os.path.abspath(ref_fasta)
    r1_abs = os.path.abspath(r1_fq)
    snippy_dir_abs = os.path.abspath(snippy_dir)

    if r2_fq is None:
        map_cmd = f'minimap2 -a -x sr "{ref_fasta}" "{r1_fq}" | samtools view -h -F 0x900 - | samtools sort -O bam > "{bam_filename}"'
        snippy_cmd = [
            "conda", "run", "-n", "snippy",
            "snippy", "--outdir", snippy_dir_abs, "--force",
            "--ref", ref_abs, "--se", r1_abs]
    else:
        r2_abs = os.path.abspath(r2_fq)
        map_cmd = f'minimap2 -a -x sr "{ref_fasta}" "{r1_fq}" "{r2_fq}" | samtools view -h -F 0x900 - | samtools sort -O bam > "{bam_filename}"'
        snippy_cmd = [
            "conda", "run", "-n", "snippy",
            "snippy", "--outdir", snippy_dir_abs, "--force",
            "--ref", ref_abs, "--R1", r1_abs, "--R2", r2_abs]

    subprocess.run(map_cmd, shell = True, check = True)
    subprocess.run(["samtools", "index", bam_filename], check = True)

    flagstat_proc = subprocess.run(["samtools", "flagstat", bam_filename], capture_output = True, text = True, check = True)
    print(flagstat_proc.stdout)
    if flagstat_filename is not None:
        with open(flagstat_filename, "w") as f:
            f.write(flagstat_proc.stdout)

    bcf_cmd = f'bcftools mpileup -Ou -f "{ref_fasta}" "{bam_filename}" | bcftools call -vc -Ov > "{bcf_vcf_filename}"'
    subprocess.run(bcf_cmd, shell = True, check = True)

    subprocess.run(snippy_cmd, check = True)
    snippy_vcf_filename = os.path.join(snippy_dir_abs, "snps.vcf")

    return bcf_vcf_filename, snippy_vcf_filename
```
### 3. Normalize and Combine VCFs with Trust Scores
- `normalise_vcf()` runs `bcftools norm -f <ref> -m -any -Ov` to split multi-variant sites into single records and standardize indel positions consistently against the reference genome.
- `combine_vcf()` combines normalized `bcftools` and `snippy` calls by `f"{chrom}_{pos}_{ref}_{alt}"`, sorts by `POS`, and sets `QUAL`, `FILTER` (`HIGH_TRUST` vs. `LOW_TRUST`), and `INFO` (`CALLERS`, `NCALLERS`, and `TRUST_SCORE` : `90` if both callers agree, `45` if only one calls it, or `0` none of them).
```python
def normalise_vcf(in_vcf, ref_fasta, out_vcf):
    subprocess.run(["bcftools", "norm", "-f", ref_fasta, "-m", "-any", "-Ov", "-o", out_vcf, in_vcf], check=True)
    return out_vcf

def trust_score(has_bcf, has_snippy):
    if has_bcf and has_snippy:
        return 90
    if has_bcf or has_snippy:
        return 45
    return 0

def combine_vcf(bcf_vcf, snippy_vcf, combined_vcf):
    bcf_rows = read_mut_list(bcf_vcf)
    snippy_rows = read_mut_list(snippy_vcf)

    bcf_map = {}
    for row in bcf_rows:
        chrom = row["CHROM"]
        pos = row["POS"]
        ref = row["REF"]
        alt = row["ALT"]
        variant_key = f"{chrom}_{pos}_{ref}_{alt}"
        bcf_map[variant_key] = row
    bcf_keys = list(bcf_map.keys())
    
    snippy_map = {}
    for row in snippy_rows:
        chrom = row["CHROM"]
        pos = row["POS"]
        ref = row["REF"]
        alt = row["ALT"]
        variant_key = f"{chrom}_{pos}_{ref}_{alt}"
        snippy_map[variant_key] = row
    snippy_keys = list(snippy_map.keys())

    combined_keys = bcf_keys + snippy_keys
    all_keys = []
    for variant_key in combined_keys:
        if variant_key not in all_keys:
            all_keys.append(variant_key)

    variant_rows = []
    for variant_key in all_keys:
        #True or False
        has_bcf = variant_key in bcf_map
        has_snippy = variant_key in snippy_map
        
        callers = []
        if has_bcf == True:
            callers.append("bcftools")
            #Get information of CHROM, POS, REF, ALT from bcf_map
            row = bcf_map[variant_key]
        if has_snippy == True:
            callers.append("snippy")
            #Get information of CHROM, POS, REF, ALT from snippy_map
            row = snippy_map[variant_key]

        score = trust_score(has_bcf, has_snippy)
        if score >= 70:
            filter = "HIGH_TRUST"
        else:
            filter = "LOW_TRUST"
        
        qual = str(score)
        info = f"CALLERS={','.join(callers)};NCALLERS={len(callers)};TRUST_SCORE={score}"
        variant_record = (row["CHROM"], row["POS"], ".", row["REF"], row["ALT"], qual, filter, info)
        variant_rows.append(variant_record)

    #Sort variant_rows by POS
    pos_only = []
    for record in variant_rows:
        pos_only.append(record[1])
    pos_only.sort()
    sorted_variant_rows = []
    for pos in pos_only:
        for record in variant_rows:
            if record[1] == pos:
                if record not in sorted_variant_rows:
                    sorted_variant_rows.append(record)

    with open(combined_vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for record in sorted_variant_rows:
            formatted_fields = []
            for field in record:
                formatted_fields.append(str(field))
            f.write("\t".join(formatted_fields) + "\n")

    return combined_vcf
```
### 4. Paired-End Pipeline Execution, Evaluation & Discussion
All three simulated genomes were run with `read_length = 100`, `pair_span = 300`, `depth = 30`, and `seed = 123`).
#### 4.1. Testing Genome (`1.0.Reference_testing.fasta`)
- Simulated reads: `1.6.testing_R1.fastq`, `1.7.testing_R2.fastq`
-  Alignment (`samtools flagstat`): `608,468` total reads (`304,234` read1 + `304,234` read2), `100.00%` mapped, `100.00%` properly paired
- Outputs: `1.8.mapped_testing_paired.bam`, `1.9.testing_flagstat.txt`, `1.10.testing_bcf_raw.vcf`, `1.11.testing_bcf_norm.vcf`, `1.12.snippy_testing_out`, `1.13.testing_snippy_norm.vcf`, `1.14.testing_combined.vcf`
#### 4.2. NC_037282.1 Genome (`2.0.NC_037282.1.fasta`)
- Simulated reads: `2.6.NC_037282.1_R1.fastq`, `2.7.NC_037282.1_R2.fastq`
- Alignment (`samtools flagstat`): `611,494` total reads (`305,747` read1 + `305,747` read2), `100.00%` mapped, `100.00%` properly paired
- Outputs: `2.8.mapped_NC_037282.1_paired.bam`, `2.9.NC_037282.1_flagstat.txt`, `2.10.NC_037282.1_bcf_raw.vcf`, `2.11.NC_037282.1_bcf_norm.vcf`, `2.12.snippy_NC_037282.1_out`, `2.13.NC_037282.1_snippy_norm.vcf`, `2.14.NC_037282.1_combined.vcf`

#### 4.3. EcoliK12-MG1655 Genome (`3.0.EcoliK12-MG1655.fasta`)
- Simulated reads: `3.6.EcoliK12-MG1655_R1.fastq`, `3.7.EcoliK12-MG1655_R2.fastq`
- Alignment (`samtools flagstat`): `1,392,510` total reads (`696,255` read1 + `696,255` read2), `100.00%` mapped, `100.00%` properly paired
- Outputs: `3.8.mapped_EcoliK12-MG1655_paired.bam`, `3.9.EcoliK12-MG1655_flagstat.txt`, `3.10.EcoliK12-MG1655_bcf_raw.vcf`, `3.11.EcoliK12-MG1655_bcf_norm.vcf`, `3.12.snippy_EcoliK12-MG1655_out`, `3.13.EcoliK12-MG1655_snippy_norm.vcf`, `3.14.EcoliK12-MG1655_combined.vcf`

#### Summary of Paired-End Precision & Recall
| Genome | Caller / Output | Precision | Recall |
|:----------------|:------------------------|:----------|:---------|
| Testing         | `bcftools` (normalised) | `97.81%`  | `97.81%` |
| Testing         | `snippy` (normalised)   | `98.08%`  | `95.62%` |
| Testing         | `combined VCF`          | `97.81%`  | `97.81%` |
| NC_037282.1     | `bcftools` (normalised) | `98.44%`  | `98.44%` |
| NC_037282.1     | `snippy` (normalised)   | `98.42%`  | `97.19%` |
| NC_037282.1     | `combined VCF`          | `98.44%`  | `98.44%` |
| EcoliK12-MG1655 | `bcftools` (normalised) | `98.74%`  | `97.81%` |
| EcoliK12-MG1655 | `snippy` (normalised)   | `99.04%`  | `96.88%` |
| EcoliK12-MG1655 | `combined VCF`          | `98.74%`  | `97.81%` |

#### Is the Combined VCF Better Than Either Single One?
- Because `combine_vcf()` takes the union of `bcftools` and `snippy` calls and keeps all records without filtering out `LOW_TRUST` sites, the combined VCF matches the higher Recall of `bcftools` (`97.81%`, `98.44%`, and `97.81%` vs. `snippy`'s `95.62%`, `97.19%`, and `96.88%`). At the same time, keeping all calls also retains false positives from either caller, so its Precision matches `bcftools` (`97.81%`, `98.44%`, and `98.74%`) rather than exceeding `snippy`'s stricter calls (`98.08%`, `98.42%`, and `99.04%`).
- Nevertheless, tagging variants as `HIGH_TRUST` (`90`) or `LOW_TRUST` (`45`) makes it straightforward to filter for high-confidence consensus calls when needed, or inspect single-caller calls when higher sensitivity is preferred.

#### Running on Real E.coli Data (`SRR25083113` vs. `EcoliK12-MG1655`)
- Real reads (`0.real.SRR25083113_1.fastq.gz`, and `0.real.SRR25083113_2.fastq.gz`) to `3.0.EcoliK12-MG1655.fasta` has no known truth set of mutations, so Precision and Recall cannot be measured directly.
- Alignment summary: Out of 2,362,240 total reads, `minimap2` mapped 1,781,282 reads (75.41%), including 1,765,658 properly paired reads (74.75%) and 10,110 singletons (0.43%).
- Unlike error-free synthetic reads simulated directly from the reference, real sequencing reads include adapter remnants, low-quality  base tails or divergent regions, along side real evolutionary differences between `SRR25083113` and `EcoliK12-MG1655`. Together, these factors explain the mapping rate at 75.41% and longer runtimes across the genome (`3.15` - `3.21` outputs).

### Visual Verification with `samtools tview` (`SRR25083113`)

To visually check read support around candidate calls from `3.21.SRR25083113_combined.vcf` against `3.15.mapped_SRR25083113_paired.bam` and `3.0.EcoliK12-MG1655.fasta`, six sites (`NC_000913.3`) were inspected in `samtools tview`: three `HIGH_TRUST` (`QUAL=90`, `TRUST_SCORE=90`) and three `LOW_TRUST` (`QUAL=45`, `TRUST_SCORE=45`).

| Position (`POS`) | `REF` -> `ALT` | `FILTER` | `tview` Read Observation |
| :--- | :--- | :--- | :--- |
| `58` | `G` -> `C` | `HIGH_TRUST` | Consistent `ALT` support across overlapping reads |
| `64` | `T` -> `C` | `HIGH_TRUST` | Consistent `ALT` support across overlapping reads |
| `301` | `CT` -> `C` | `HIGH_TRUST` | Consistent deletion support across overlapping reads |
| `213` | `T` -> `C` | `LOW_TRUST` | Partial read support (only supported by a subset of overlapping reads) |
| `225` | `C` -> `CACCACCACCATCACCATT` | `LOW_TRUST` | Partial read support around a insertion region |
| `867` | `C` -> `T` | `LOW_TRUST` | Consistent `ALT` support across overlapping reads despite single-caller status |

- `HIGH_TRUST` sites (`58`, `64`, `301`): All three inspected sites showed clear, consistent read support in `samtools tview`, matching the higher confidence assigned when both callers agree (`NCALLERS=2`, `TRUST_SCORE=90`).
- `LOW_TRUST` sites (`213`, `225`, `867`): Position `867` showed consistent `ALT` support across the inspected reads, whereas positions `213` and `225` only had partial read support.

This highlights that single-caller (`LOW_TRUST`) calls include both well-supported variants missed or filtered out by one caller (such as `867`) and partially supported or ambiguous sites (such as `213` and `225`).

### AI Declaration
During the refinement of this project, Gemini was used as a writing and comprehension aid to:
- Debug, reorganise code structure, discuss conclusions of tests
- Write commands relevant to a designed file to export (vcf, fastq) in simulated mutation 
- Clarify normalization workflows and write function to normalise vcf files
- Improve the formatting (table, head titles, bullets) of the markdown file
