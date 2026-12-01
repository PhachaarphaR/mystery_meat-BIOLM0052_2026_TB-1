cd "/drives/c/Users/ASUS/Desktop/meat outlet"
ls
mkdir -p scripts
cat > scripts/01_prepare_data.sh << 'EOF'
#!/bin/bash
mkdir -p work
for file in outlet_*/*.fasta
do
  outlet=$(dirname "$file")
  name=$(basename "$file" .fasta)
  sed "s/>.*/&_$outlet/" "$file" > "work/${name}_${outlet}.fasta"
done
cat work/*.fasta > all_sequences.fasta
grep -c ">" all_sequences.fasta
EOF