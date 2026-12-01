# mystery_meat-BIOLM0052_2026_TB-1
All of this code is for mystery meat exercise in BIOLM0052_2026_TB-1

## 1. โครงสร้าง Repository

```
.
├── README.md
├── data/
│   ├── raw/                
│   └── processed/         
├── all script                   
│   ├── 01_clean_data.py
│   ├── 02_analysis.py
│   └── 03_visualize.py
└── outputs/
    ├── figures/
    └── tables/
```

## 2. Software Dependencies

| Program | version |
|---|---|
| R | 4.6.1 |
| Python   | 3.14.6|
Alignment for step2:https://www.ebi.ac.uk/jdispatcher/msa/clustalo (Clustal omega)
Alignment for step8:https://www.ebi.ac.uk/jdispatcher/msa/mafft/summary?jobId=mafft-I20261201-135610-0112-69679843-p1m (MAFT MSA)
** output format in parameter use:pearson/Fasta
            

ระบบปฏิบัติการที่ทดสอบ: (เช่น Windows 11, macOS 14, Ubuntu 22.04)

## 3. all of code
#step1 in bash (do the tag header)
```bash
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
```
#step2. align DNA in clustal omega


#Step3,4. Calculate distance,PCoA,K-means group and find representative in each group
```

```
#step5. find ORF and protein
```
```
#step6,7.BLASTP and get references

#step8.Align protein 

#step9. phylogenetic tree in R programming
```
```

ผลลัพธ์จะอยู่ที่ `outputs/` เวลารันทั้งหมดโดยประมาณ: X นาที

## 5. Parameters ที่ใช้

| Parameter | ค่า | ใช้ที่ไหน / เหตุผล |
|---|---|---|
| random seed | 42 | ให้ผลซ้ำได้ |
| train/test split | 80/20 | ... |
| threshold | ... | ... |
| hyperparameters | ... | ... |

## 6. Manual Steps

ขั้นตอนที่ต้องทำด้วยมือ (ถ้าไม่มี ให้เขียนว่า "ไม่มี")

1. ดาวน์โหลดไฟล์ `xxx.csv` จาก [ลิงก์] แล้ววางที่ `data/raw/`
2. (เช่น) แก้ชื่อคอลัมน์ในไฟล์ ... เพราะ ...
3. (เช่) ตั้งค่า API key ในไฟล์ `.env` (ดูตัวอย่างใน `.env.example`)

## 7. ผลลัพธ์หลัก

สรุปผลสำคัญสั้นๆ พร้อมอ้างอิงรูป/ตารางใน `outputs/`

## 8. Reflection: เหตุผลของการเลือกเครื่องมือและวิธีวิเคราะห์

### 8.1 ทำไมเลือกเครื่องมือเหล่านี้
- ทำไมใช้ Python/R/อื่นๆ (เทียบกับทางเลือกอื่นอย่างไร)
- ทำไมเลือก library หลักๆ

### 8.2 ทำไมเลือกวิธีวิเคราะห์นี้
- ทำไมเลือกโมเดล/สถิติ/เทคนิคนี้ ไม่ใช้อันอื่น
- สมมติฐาน (assumptions) ที่ใช้ และตรวจสอบอย่างไร

### 8.3 การตัดสินใจเชิงวิธีการที่สำคัญ
- จัดการ missing values / outliers อย่างไร และทำไม
- การเลือกตัวแปร, การแปลงข้อมูล
- ทางเลือกที่ลองแล้วไม่ใช้ พร้อมเหตุผล

### 8.4 ข้อจำกัดและสิ่งที่จะปรับปรุง
- ข้อจำกัดของข้อมูลและวิธีการ
- ถ้ามีเวลาเพิ่มจะทำอะไร

## 9. ผู้จัดทำ

ชื่อ, วิชา/โครงการ, วันที่ส่ง
