import re
import unittest


class Genom:
    """
        Diese Klasse repräsentiert eine Zeile eines SAM-Files.
        Dabei sind folgende Attribute in dem BAM-File immer notwendigerweise enthalten:
        1 QNAME: Query template NAME: M04056:505:000000000-GJ2JM:1:1103:6838:25753
        2 FLAG: 163
        3 RNAME: chrM
        4 POS: 3562
        5 MAPQ: 60
        6 CIGAR: 73M
        7 RNEXT: =
        8 PNEXT: 3562
        9 TLEN: -73
        10 SEQ: GGGAACCCCCCTCCCCATACCCAACCCCCTGGTCAACCTCAACCTAGGCCTCCTATTTATTCTAGCCACCTCT
        11 QUAL: NMBBBBBBBBBBBBGGGGGGGGGGHHCGGGGGGHFHHHHHHFHHHHHGFECGFHHFFHHHFGHHFFGHHGFGAGG
        Zusatztags, in diesem Bam-File:
        12 NM-Tag: NM:i:2
        13 MD-Tag: MD:Z:0A0T71
        14 AS-Tag: AS:i:71
        15 XS-Tag: XS:i:0
        16 RG-Tag: RG:Z:20231020-1
        - Die genauen Spezifikationen können unter folgendem Link eingesehen werden:
        https://samtools.github.io/hts-specs/SAMv1.pdf
        - Die Zusatztags sind in diesem Dokument näher beschrieben:
        http://samtools.github.io/hts-specs/SAMtags.pdf
    """

    def __init__(self, qname, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual, nm_tag, md_tag, as_tag,
                 xs_tag, rg_tag):
        self.qname = qname
        self.flag = flag
        self.rname = rname
        self.pos = pos
        self.mapq = int(mapq)
        self.cigar = cigar
        self.rnext = rnext
        self.pnext = pnext
        self.tlen = int(tlen)
        self.seq = seq
        self.qual = qual
        self.nm_tag = nm_tag.split(':')[2]
        self.md_tag = md_tag.split(':')[2]
        self.as_tag = as_tag.split(':')[2]
        self.xs_tag = xs_tag
        self.rg_tag = rg_tag

    def valid_flag(self, flag_relevant_bits, value_relevant_bits):
        """Diese Methode prüft, ob die Bits der Flag übereinstimmen mit einer vorgegebenen Flag.

        Args:
            flag_relevant_bits: Die Bits, die relevant sind.
            value_relevant_bits: Der Wert, den die relevanten Bits haben sollen.

        Returns:
            True, wenn die relevanten Bits der Flag den vorgegebenen Wert haben, sonst False.
        """
        return (int(self.flag) & flag_relevant_bits) == value_relevant_bits

    def __str__(self):
        return f"""
QNAME: {self.qname}
FLAG: {self.flag}
RNAME: {self.rname}
POS: {self.pos}
MAPQ: {self.mapq}
CIGAR: {self.cigar}
RNEXT: {self.rnext}
PNEXT: {self.pnext}
TLEN: {self.tlen}
SEQ: {self.seq}
QUAL: {self.qual}
NM_TAG: {self.nm_tag}
MD_TAG: {self.md_tag}
AS_TAG: {self.as_tag}
XS_TAG: {self.xs_tag}
RG_TAG: {self.rg_tag}
        """

    def get_soft_clipping_indexes(self):
        matches = re.findall(r"(\d+)S", self.cigar)
        if len(matches) == 0:
            return None
        if len(matches) > 2:
            raise ValueError("Cigar string corrupted: There should be exactly two 'S' in a cigar string")
        match_first = re.findall(r"^(\d+)S", self.cigar)
        match_last = re.findall(r"(\d+)S$", self.cigar)
        if len(match_first) == 0 and len(match_last) == 0:
            return [None, None]
        if len(match_first) == 0:
            return [None, int(match_last[0])]
        if len(match_last) == 0:
            return [int(match_first[0]), None]
        return [int(match_first[0]), int(match_last[0])]

    def is_reference_base(self):
        if self.md_tag == str(abs(self.tlen)) and (str(self.tlen) + 'M') in self.cigar:
            return True
        else:
            return False

    def cigar_string_available(self):
        if self.cigar == "*":
            return False
        return True

    def get_soft_clipped_sequence(self):
        indexes = self.get_soft_clipping_indexes()
        if indexes[0] is None and indexes[1] is None:
            return None
        if indexes[0] is not None and indexes[1] is None:
            return self.seq[indexes[0]: len(self.seq)]
        if indexes[0] is None and indexes[1] is not None:
            return self.seq[0: (len(self.seq) - indexes[1])]
        return self.seq[indexes[0]: (len(self.seq) - indexes[1])]


    def get_reference_base_if_no_changes_in_md_tag(self):
        """Diese Methode gibt den Referenzbasenstring zurück, wenn es keine Änderungen im MD-Tag gibt.
        Es werden erst die Softclips durch den Cigarstring gekürzt und dann die Basensequenz zurückgegeben

        Falls es Änderungen im MD-Tag gibt, wird None zurückgegeben.
        :return: Basenstring ohne Softclips oder None
        """
        if not self.is_reference_base():
            return None
        return self.get_soft_clipped_sequence()

    def remove_insertions_know_from_cigar_string_from_seq(self):
        matches = re.findall(r"(\d+)I", self.cigar)
        if len(matches) == 0:
            return self.seq

        final_sequence = self.seq
        matches = re.findall(r"(\d+)(\w)", self.cigar)
        index = 0
        for match in matches:
            digit = int(match[0])
            char = match[1]
            if char == 'I':
                final_sequence = final_sequence[:index] + final_sequence[index + digit:]
            elif char == 'M' or 'S':
                index += digit
            else:
                continue
        return final_sequence

    def remove_insertions_and_soft_clips(self):
        """Diese Methode entfernt Insertionen und Softclips aus der Sequenz.

        Returns:
            Die Sequenz ohne Insertionen und Softclips.
        """
        seq = self.remove_insertions_know_from_cigar_string_from_seq()

        indexes = self.get_soft_clipping_indexes()
        if indexes[0] is None and indexes[1] is None:
            return None
        if indexes[0] is not None and indexes[1] is None:
            return seq[indexes[0]: len(seq)]
        if indexes[0] is None and indexes[1] is not None:
            return seq[0: (len(seq) - indexes[1])]
        return seq[indexes[0]: (len(seq) - indexes[1])]

    def get_reference_base_with_changed_md_tag(self):
        if self.is_reference_base():
            return self.get_reference_base_if_no_changes_in_md_tag()

        # change the bases from md_tag
        if '^' in self.md_tag:
            print("There are deletions in the sequence, which is not implemented yet.")
            return None

        referenz_base = self.remove_insertions_and_soft_clips()
        changed_base = list(referenz_base)
        matches = re.findall(r"(\d+|\w)", self.md_tag)
        index = 0

        for match in matches:
            # if match only contains [0-9], it is a number
            if re.match(r"[0-9]", match):
                index += int(match)
            else:
                changed_base[index] = match
                index += 1

        return ''.join(changed_base)


class TestGenom(unittest.TestCase):
    def test_remove_insertions_know_from_cigar_string_from_seq(self):
        genom = Genom(
            qname="M04056:505:000000000-GJ2JM:1:1103:6838:25753",
            flag=163,
            rname="chrM",
            pos=3562,
            mapq=60,
            cigar="2S3I5M",
            rnext="=",
            pnext=3562,
            tlen=-76,
            seq="GGAAABCBCB",
            qual="",
            nm_tag="NM:i:2",
            md_tag="MD:Z:0A0T71",
            as_tag="AS:i:71",
            xs_tag="XS:i:0",
            rg_tag="RG:Z:20231020-1"
        )
        without_insertions = genom.remove_insertions_know_from_cigar_string_from_seq()
        self.assertEqual(without_insertions, "GGBCBCB")

        genom = Genom(
            qname="M04056:505:000000000-GJ2JM:1:1103:6838:25753",
            flag=163,
            rname="chrM",
            pos=3562,
            mapq=60,
            cigar="2S1I5M",
            rnext="=",
            pnext=3562,
            tlen=-76,
            seq="GGAAABCBCB",
            qual="",
            nm_tag="NM:i:2",
            md_tag="MD:Z:0A0T71",
            as_tag="AS:i:71",
            xs_tag="XS:i:0",
            rg_tag="RG:Z:20231020-1"
        )
        without_insertions = genom.remove_insertions_know_from_cigar_string_from_seq()
        self.assertEqual(without_insertions, "GGAABCBCB")

    def test_get_reference_base_with_changed_md_tag(self):
        genom = Genom(
            qname="M04056:505:000000000-GJ2JM:1:1103:6838:25753",
            flag=163,
            rname="chrM",
            pos=3562,
            mapq=60,
            cigar="2S3I5M0S",
            rnext="=",
            pnext=3562,
            tlen=-76,
            seq="GGAAABCBCB",
            qual="",
            nm_tag="NM:i:2",
            md_tag="MD:Z:0A4",
            as_tag="AS:i:71",
            xs_tag="XS:i:0",
            rg_tag="RG:Z:20231020-1"
        )
        changed_base = genom.get_reference_base_with_changed_md_tag()
        self.assertEqual(changed_base, "ACBCB")
