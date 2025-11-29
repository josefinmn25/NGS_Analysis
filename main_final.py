from Genom import *
import pysam
import openpyxl
from typing import List

excel_datei = "./Auswertung_IGV_Patient_32.xlsx"
spalte_chr_name = 3
spalte_basenpaar_anfang = 5

bam_datei = "./bamfiles/20231107-32_S1.bam"
# chromosom_rname = "chr1"
# basen_paar_anfang = "40361232"
#chromosom_rname = "chr2"
#basen_paar_anfang = "113982017"
chromosom_rname = "chr1"
basen_paar_anfang = "16200658"

quality = 60


def index_in_mikrosatellit(index, mikrosatellit_range):
    if mikrosatellit_range[0] <= index <= mikrosatellit_range[1]:
        return True
    return False


def read_bam_file(bamfile):
    data = pysam.view(bamfile).split("\n")
    reads = []
    for read in data:
        attributes = read.split()
        if len(attributes) < 8:
            continue
        reads.append(
            Genom(
                qname=attributes[0],
                flag=attributes[1],
                rname=attributes[2],
                pos=attributes[3],
                mapq=attributes[4],
                cigar=attributes[5],
                rnext=attributes[6],
                pnext=attributes[7],
                tlen=attributes[8],
                seq=attributes[9],
                qual=attributes[10],
                nm_tag=attributes[11],
                md_tag=attributes[12],
                as_tag=attributes[13],
                xs_tag="",
                rg_tag=""
            )
        )
    return reads


def get_count_of_microsatellites(reads: List[Genom], chr_rname: str, base_start: str, quality_read: int):
    base_pair_start = str(int(base_start) + 1)
    reads_matched_criteria = []

    for read in reads:
        if read.mapq == quality_read and read.valid_flag(0b011000001111,
                                                         0b11) and read.rname == chr_rname and read.pos == base_pair_start:
            reads_matched_criteria.append(read)

    #print(f"Anzahl der Reads, die Kriterien entsprechen: {len(reads_matched_criteria)}")

    # get reference base
    reference_base = ""
    for read in reads_matched_criteria:
        if read.is_reference_base() is False:
            continue
        reference_base = read.get_reference_base_if_no_changes_in_md_tag()
        break

    if reference_base == "":
        for read in reads_matched_criteria:
            if read.cigar_string_available() is False:
                continue
            reference_base = read.get_reference_base_with_changed_md_tag()
            if reference_base is not None:
                #print("Reference base derived from this read: ")
                #print(read)
                break

    if reference_base is None:
        return 0, 0, 0, 0
    #print(f"Reference base: {reference_base} \nReference base length: {len(reference_base)}")
    # find microsatellite
    microsatellite_pattern = r'((\w)\2{9,})'
    matches = re.finditer(microsatellite_pattern, reference_base)
    occurrences = [(match.start(), match.end() - 1) for match in matches]
    #print(occurrences)

    total_count_of_mutations_in_microsatellites = 0
    total_count_md_tag_founds = 0
    total_count_cigar_string_founds = 0

    for read in reads_matched_criteria:
        matches = re.findall(r"(\d+)([A-Z])", read.cigar)
        index = 0
        read_found = False
        for match in matches:
            action = match[1]
            digit = int(match[0])
            if action == 'S':
                continue

            index += digit
            if action == 'I':
                for occurrence in occurrences:
                    if index_in_mikrosatellit(index, occurrence):
                        total_count_of_mutations_in_microsatellites += 1
                        total_count_cigar_string_founds += 1
                        read_found = True
                        break
            if read_found:
                break

        if read_found:
            continue

        tmp = ""
        index = 0
        for char in read.md_tag:
            if char.isnumeric():
                tmp = tmp + char
            elif char == '^':
                continue
            else:
                if tmp != "":
                    index += int(tmp)
                tmp = ""
                if char.isalnum():
                    for mikrosatellit in occurrences:
                        if index_in_mikrosatellit(index, mikrosatellit):
                            total_count_md_tag_founds += 1
                            total_count_of_mutations_in_microsatellites += 1
                            read_found = True
                    index += 1
                    if read_found:
                        break
            if read_found:
                break

    return total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds, len(
        reads_matched_criteria)


def get_count_of_microsatellites_in_total(reads: List[Genom], chr_rname: str, base_start: str, quality_read: int):
    base_pair_start = str(int(base_start) + 1)
    reads_matched_criteria = []

    for read in reads:
        if read.mapq == quality_read and read.valid_flag(0b011000001111,
                                                         0b11) and read.rname == chr_rname and read.pos == base_pair_start:
            reads_matched_criteria.append(read)

    print(f"Anzahl der Reads, die Kriterien entsprechen: {len(reads_matched_criteria)}")

    # get reference base
    reference_base = ""
    for read in reads_matched_criteria:
        if read.is_reference_base() is False:
            continue
        reference_base = read.get_reference_base_if_no_changes_in_md_tag()
        break

    if reference_base == "":
        for read in reads_matched_criteria:
            if read.cigar_string_available() is False:
                continue
            reference_base = read.get_reference_base_with_changed_md_tag()
            if reference_base is not None:
                #print("Reference base derived from this read: ")
                #print(read)
                break

    if reference_base is None:
        return 0, 0, 0, 0
    #print(f"Reference base: {reference_base} \nReference base length: {len(reference_base)}")
    # find microsatellite
    microsatellite_pattern = r'((\w)\2{9,})'
    matches = re.finditer(microsatellite_pattern, reference_base)
    occurrences = [(match.start(), match.end() - 1) for match in matches]
    #print(occurrences)

    total_count_of_mutations_in_microsatellites = 0
    total_count_md_tag_founds = 0
    total_count_cigar_string_founds = 0

    for read in reads_matched_criteria:
        matches = re.findall(r"(\d+)([A-Z])", read.cigar)
        index = 0
        read_found = False
        for match in matches:
            action = match[1]
            digit = int(match[0])
            if action == 'S':
                continue

            index += digit
            if action == 'I':
                for occurrence in occurrences:
                    if index_in_mikrosatellit(index, occurrence):
                        total_count_of_mutations_in_microsatellites += digit
                        total_count_cigar_string_founds += digit

        tmp = ""
        index = 0
        for char in read.md_tag:
            if char.isnumeric():
                tmp = tmp + char
            else:
                if tmp != "":
                    index += int(tmp)
                tmp = ""
                if char.isalnum():
                    for mikrosatellit in occurrences:
                        if index_in_mikrosatellit(index, mikrosatellit):
                            total_count_md_tag_founds += 1
                            total_count_of_mutations_in_microsatellites += 1
                    index += 1

    return total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds, len(
        reads_matched_criteria)

if __name__ == '__main__':
    workbook = openpyxl.load_workbook(excel_datei)
    sheet_read = workbook['Tabelle1']
    sheet_write = workbook.create_sheet("Auswertung")
    reads = read_bam_file(bam_datei)

    # test_chr_name = 'chr2'
    # test_base_start = '16076220'
    # count_of_mutations_in_microsatellites, count_md_tag_founds, count_cigar_string_founds, count_of_reads = \
    #     get_count_of_microsatellites(
    #     reads, test_chr_name, test_base_start, quality)

    counter_row = 1
    sheet_write.cell(row=counter_row, column=1, value="Chromosom_RNAME")
    sheet_write.cell(row=counter_row, column=2, value="Basenpaar_Anfang")
    sheet_write.cell(row=counter_row, column=4, value="Anzahl_Mutationen_in_Mikrosatelliten_reads")
    sheet_write.cell(row=counter_row, column=5, value="Anzahl_MD_Tag_Founds")
    sheet_write.cell(row=counter_row, column=6, value="Anzahl_Cigar_String_Founds")
    sheet_write.cell(row=counter_row, column=7, value="Anzahl_gültiger_Reads")
    sheet_write.cell(row=counter_row, column=8, value="Gesamtzahl_Mutationen_in_Mikrosatelliten_reads")
    sheet_write.cell(row=counter_row, column=9, value="Gesamtzahl_MD_Tag_Founds")
    sheet_write.cell(row=counter_row, column=10, value="Gesamtzahl_Cigar_String_Founds")
    counter_row = 2
    chr_rname = sheet_read.cell(row=counter_row, column=spalte_chr_name).value
    base_start = sheet_read.cell(row=counter_row, column=spalte_basenpaar_anfang).value

    while chr_rname is not None and base_start is not None:
        print(f"Processing: {chr_rname} {base_start}")
        count_of_mutations_in_microsatellites, count_md_tag_founds, count_cigar_string_founds, count_of_reads = get_count_of_microsatellites(
            reads, chr_rname, base_start, quality)

        count_all_mutations_total, count_md_tag_founds_total, count_cigar_string_founds_total, count_of_reads_total = get_count_of_microsatellites_in_total(
            reads, chr_rname, base_start, quality)

        sheet_write.cell(row=counter_row, column=1, value=chr_rname)
        sheet_write.cell(row=counter_row, column=2, value=base_start)
        sheet_write.cell(row=counter_row, column=4, value=count_of_mutations_in_microsatellites)
        sheet_write.cell(row=counter_row, column=5, value=count_md_tag_founds)
        sheet_write.cell(row=counter_row, column=6, value=count_cigar_string_founds)
        sheet_write.cell(row=counter_row, column=7, value=count_of_reads)
        sheet_write.cell(row=counter_row, column=8, value=count_all_mutations_total)
        sheet_write.cell(row=counter_row, column=9, value=count_cigar_string_founds_total)
        sheet_write.cell(row=counter_row, column=10, value=count_md_tag_founds_total)
        counter_row += 1
        chr_rname = sheet_read.cell(row=counter_row, column=spalte_chr_name).value
        base_start = sheet_read.cell(row=counter_row, column=spalte_basenpaar_anfang).value
        workbook.save(excel_datei)
    workbook.close()

class TestMain(unittest.TestCase):
    def test_1(self):
        listGenom: List[Genom] = []
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="3S4M3I25M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGAAACCAAGGTTTTTTTTATTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:18T10",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
            reads_matched_criteria) = get_count_of_microsatellites(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 1)
        self.assertEqual(total_count_md_tag_founds, 1)
        self.assertEqual(total_count_cigar_string_founds, 0)

        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites_in_total(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 1)
        self.assertEqual(total_count_md_tag_founds, 1)
        self.assertEqual(total_count_cigar_string_founds, 0)

    def test_2(self):
        listGenom: List[Genom] = []
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="3S12M3D14M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGCCAAGGTTTTTTTTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:12^TTT14",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="3S29M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGCCAAGGTTTTTTTTTTTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:29",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 2)
        self.assertEqual(total_count_md_tag_founds, 1)
        self.assertEqual(total_count_cigar_string_founds, 0)

        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites_in_total(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 3)
        self.assertEqual(reads_matched_criteria, 2)
        self.assertEqual(total_count_md_tag_founds, 3)
        self.assertEqual(total_count_cigar_string_founds, 0)

    def test_3(self):
        listGenom: List[Genom] = []
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="3S10M2I19M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGCCAAGGTTTTTTTTTTTTTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:29",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 1)
        self.assertEqual(total_count_md_tag_founds, 0)
        self.assertEqual(total_count_cigar_string_founds, 1)

        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites_in_total(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 2)
        self.assertEqual(reads_matched_criteria, 1)
        self.assertEqual(total_count_md_tag_founds, 0)
        self.assertEqual(total_count_cigar_string_founds, 2)

    def test_3_2(self):
        listGenom: List[Genom] = []
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="310M2D17M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGCCAAGGTTTTTTTTTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:10^TT17",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="3S29M",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBBACGGCCAAGGTTTTTTTTTTTGCGACCCA",
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:29",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 2)
        self.assertEqual(total_count_md_tag_founds, 1)
        self.assertEqual(total_count_cigar_string_founds, 0)

        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites_in_total(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 2)
        self.assertEqual(reads_matched_criteria, 2)
        self.assertEqual(total_count_md_tag_founds, 2)
        self.assertEqual(total_count_cigar_string_founds, 0)


    def test_4(self):
        listGenom: List[Genom] = []
        listGenom.append(
            Genom(
                qname="",
                flag="3",
                rname="chrtest",
                pos="2",
                mapq="60",
                cigar="2S11M2S",
                rnext="=",
                pnext="3562",
                tlen="-73",
                seq="BBAAAAAAAAAATBB", # reference base: TATAAAAAAAAAA
                qual="",
                nm_tag="NM:i:0",
                md_tag="MD:Z:10A",
                as_tag="AS:i:71",
                xs_tag="",
                rg_tag=""
            )
        )
        (total_count_of_mutations_in_microsatellites, total_count_md_tag_founds, total_count_cigar_string_founds,
         reads_matched_criteria) = get_count_of_microsatellites(listGenom, "chrtest", "1", 60)
        self.assertEqual(total_count_of_mutations_in_microsatellites, 1)
        self.assertEqual(reads_matched_criteria, 1)
        self.assertEqual(total_count_md_tag_founds, 1)
        self.assertEqual(total_count_cigar_string_founds, 0)

