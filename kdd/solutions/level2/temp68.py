from rdkit import Chem


def level_function(sequence):
    if not isinstance(sequence, str):
        return None
    sequence = sequence.strip().upper()
    if not sequence or set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"):
        return None
    peptide = Chem.MolFromSequence(sequence, flavor=0)
    return Chem.MolToSmiles(peptide, isomericSmiles=True) if peptide is not None else None


if __name__ == '__main__':
    seq = 'AGL'
    print(f'Output: {seq}{level_function(seq)}')
    seq2 = 'ACDEF'
    print(f'Output: {seq2}{level_function(seq2)}')
