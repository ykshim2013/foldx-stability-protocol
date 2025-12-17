# Troubleshooting Guide

Common issues and solutions when running FoldX stability analysis.

---

## Installation Issues

### FoldX not found

**Error:**
```
Error: FoldX not found at: /path/to/foldx
```

**Solutions:**
1. Verify FoldX installation path
2. Edit `config/foldx_config.sh` with correct path
3. Ensure FoldX is executable: `chmod +x /path/to/foldx`
4. Check license: FoldX requires academic license from http://foldxsuite.crg.eu/

### Missing rotabase.txt

**Error:**
```
Warning: rotabase.txt not found
```

**Solutions:**
1. FoldX 5.0+ has built-in rotamer library (usually fine to ignore)
2. If needed, specify path in config: `export ROTABASE="/path/to/rotabase.txt"`
3. Download from FoldX website if missing

---

## Structure Preparation Issues

### RepairPDB fails

**Error:**
```
RepairPDB failed
```

**Possible causes and solutions:**

1. **Missing atoms**
   ```bash
   # Check for missing residues
   grep "REMARK 465" structure.pdb
   ```
   - Use homology modeling to fill gaps
   - Or exclude variants in missing regions

2. **Non-standard residues**
   ```bash
   # Find non-standard residues
   grep "^HETATM" structure.pdb | awk '{print $4}' | sort -u
   ```
   - Remove ligands/waters: `grep "^ATOM" structure.pdb > structure_clean.pdb`
   - Or use `--ignore-unrecognized-res`

3. **Chain ID issues**
   ```bash
   # Check chain IDs
   grep "^ATOM" structure.pdb | awk '{print substr($0, 22, 1)}' | sort -u
   ```
   - Ensure chain IDs match your variant file

### Structure too large

**Error:**
```
Memory allocation failed
```

**Solutions:**
1. Run on system with more RAM
2. Extract only relevant chains
3. Use `--backbone-only` for initial testing

---

## BuildModel Issues

### Variant position not found

**Error:**
```
Error: Position 135 not found in chain A
```

**Causes:**
1. **Wrong numbering:** PDB uses different numbering than UniProt
   - Check actual residue numbers in PDB
   - Calculate offset: `PDB_pos = UniProt_pos + offset`

2. **Wrong chain:** Variant is in different chain
   ```bash
   # Find where residue 135 actually is
   grep "^ATOM" structure.pdb | awk '{if (substr($0, 23, 4)+0 == 135) print}'
   ```

3. **Missing residue:** Position is in unmodeled region
   - Check REMARK 465 for missing residues
   - Exclude variant from analysis

### Wrong wildtype residue

**Error:**
```
Warning: Expected K at position 135, found R
```

**Causes:**
1. Variant already present in structure
2. Numbering offset not applied
3. Different isoform/sequence

**Solutions:**
1. Use wildtype structure
2. Apply correct numbering offset
3. Verify sequence matches your reference

### All ΔΔG values are 0.0

**Causes:**
1. Mutation file format error
2. Position doesn't exist
3. Same amino acid (WT = MUT)

**Check:**
```bash
# Verify mutation file format
cat individual_list.txt
# Should be: AK135R;  (Chain, WT_AA, Position, MUT_AA, semicolon)

# Verify residue in structure
grep "^ATOM.*CA.*A.*135" structure.pdb
```

### FoldX hangs indefinitely

**Causes:**
1. Very large structure
2. Memory exhaustion
3. Corrupt PDB file

**Solutions:**
1. Set timeout: `timeout 600 foldx --command=BuildModel ...`
2. Check system memory
3. Validate PDB format

---

## Result Interpretation Issues

### High variance (IQR > 3.0)

**Causes:**
1. Flexible loop region
2. Multiple conformations possible
3. Insufficient replicates

**Solutions:**
1. Increase replicates to 20-50
2. Use structural ensemble (multiple starting conformations)
3. Report high uncertainty in results
4. Consider experimental validation

### Unexpected negative ΔΔG for destabilizing mutations

**Causes:**
1. Force field limitations
2. Compensatory interactions
3. Different starting structure

**Considerations:**
1. FoldX is not perfect (~0.8 kcal/mol RMSE)
2. Compare with other methods (Rosetta, DUET)
3. Report as caveat
4. Consider experimental validation

### Extreme ΔΔG values (> 10 kcal/mol)

**Causes:**
1. Steric clash not resolved
2. Buried charge introduction
3. Modeling artifact

**Actions:**
1. Inspect mutant structure visually
2. Check for clashes
3. May need manual investigation
4. Consider as "highly destabilizing" without exact value

---

## Batch Processing Issues

### Some variants fail in batch

**Check logs:**
```bash
# Find failed variants
grep "FAILED" results/batch_processing.log

# Check individual log
cat results/VariantName/foldx.log
```

**Common causes:**
1. Position not in structure
2. Wrong chain specification
3. Invalid variant format

### Parallel processing crashes

**Solutions:**
1. Reduce parallel jobs: `--parallel 2`
2. Check available memory
3. Ensure temp directory has space

---

## Python Script Issues

### Missing dependencies

**Error:**
```
ModuleNotFoundError: No module named 'pandas'
```

**Solution:**
```bash
pip install numpy pandas scipy matplotlib
```

### CSV parsing errors

**Check file format:**
```bash
# View first few lines
head -5 variants.csv

# Check for hidden characters
cat -A variants.csv | head
```

**Ensure:**
- UTF-8 encoding
- Unix line endings (LF, not CRLF)
- No trailing whitespace

---

## Getting Help

If you can't resolve an issue:

1. **Check FoldX documentation:** http://foldxsuite.crg.eu/command
2. **Search FoldX mailing list archives**
3. **Open GitHub issue** with:
   - Error message
   - Steps to reproduce
   - FoldX version
   - Operating system
   - Input files (if possible)

---

## Version Compatibility

| FoldX Version | Status | Notes |
|---------------|--------|-------|
| 5.0+ | ✓ Supported | Recommended |
| 4.0 | ⚠ Partial | May need parameter adjustments |
| 3.x | ✗ Unsupported | Different command syntax |
