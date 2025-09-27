import re

# Constants
LATIN_ALPHABET = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
FRANKENSTEIN_COINCIDENCE_INDEX = 0.06578892045959478

def vig_encrypt(key: str, plaintext: str, alphabet: str=LATIN_ALPHABET) -> str:
    """
    Encrypts a plaintext string using the Vigenère cipher.

    Args:
        key (str): The keyword to use for encryption.
        plaintext (str): The message to be encrypted.
        alphabet (str): The alphabet to use for encryption, in order. Defaults to LATIN_ALPHABET.

    Returns:
        str: The encrypted ciphertext.
    """
    ciphertext = ''
    for i in range(len(plaintext)):
        # Calculate the index of the new character in the alphabet.
        # This is done by adding the index of the plaintext character and the key character.
        # The key character is chosen by repeating the key using the modulo operator.
        # The sum is then taken modulo the length of the alphabet to wrap around.
        ciphertext += alphabet[(alphabet.index(plaintext[i])+alphabet.index(key[i%(len(key))]))%len(alphabet)]
    return ciphertext

def vig_decrypt(key: str, ciphertext: str, alphabet: str=LATIN_ALPHABET) -> str:
    """
    Decrypts a ciphertext string using the Vigenère cipher.

    Args:
        key (str): The keyword to use for decryption.
        ciphertext (str): The message to be decrypted.
        alphabet (str): The alphabet to use for decryption, in order. Defaults to LATIN_ALPHABET.

    Returns:
        str: The decrypted plaintext.
    """
    plaintext = ''
    for i in range(len(ciphertext)):
        # Calculate the index of the original character in the alphabet.
        # This is done by subtracting the index of the key character from the ciphertext character.
        # The key character is chosen by repeating the key using the modulo operator.
        # The result is taken modulo the length of the alphabet to handle negative values correctly.
        plaintext += alphabet[(alphabet.index(ciphertext[i])-alphabet.index(key[i%(len(key))]))%len(alphabet)]
    return plaintext

def friedman_test(ciphertext: str, alphabet: str=LATIN_ALPHABET, index_coincidence: float=FRANKENSTEIN_COINCIDENCE_INDEX) -> int:
    """
    Estimates the key length of a Vigenère cipher using the Friedman test.

    Args:
        ciphertext (str): The ciphertext to analyse.
        alphabet (str): The alphabet used for encryption. Defaults to LATIN_ALPHABET.
        index_coincidence (float): The expected index of coincidence for the language. Defaults to FRANKENSTEIN_COINCIDENCE_INDEX.

    Returns:
        int: An estimate of the key length.
    """
    frequency_table = [ciphertext.count(letter) for letter in alphabet]
    N = sum(frequency_table)
    # Calculate the observed index of coincidence for the ciphertext
    observed_index_coincidence = sum([(frequency*frequency-frequency) for frequency in frequency_table])/(N*N-N)
    # Calculate the expected keylength using the formula:
    # keylength = (IC - IC_random) / (IC_observed - IC_random)
    # Where IC_random is estimated as 1/len(alphabet)
    return int(((index_coincidence - 1/len(alphabet))/(observed_index_coincidence - 1/len(alphabet)))//1)

def enhanced_friedman_test(ciphertext: str, alphabet: str=LATIN_ALPHABET, upper_search_limit: int=50, filename: str='results.sty'):
    """
    Enhances the Friedman test by calculating the average index of coincidence for various keylengths, and stores the data in a file.

    Args:
        ciphertext (str): The ciphertext to analyse.
        alphabet (str): The alphabet used for encryption. Defaults to LATIN_ALPHABET.
        upper_search_limit (int): The maximum keylength to test. Defaults to 50.
        filename (str): The name of the file to write the results to. Defaults to 'results.sty'.

    File format:
        CSV: keylength, average_index_of_coincidence
    """
    coincidences = []
    for keywordlength in range(2, upper_search_limit):
        # Finding the index of coincidence for each keywordlength
        total_coincidence = 0
        for i in range(keywordlength):
            # Splitting the ciphertext into samples
            sample = ciphertext[i::keywordlength]
            frequency_table = [sample.count(letter) for letter in alphabet]
            N = sum(frequency_table)
            # Calculate the index of coincidence for this sample
            total_coincidence += sum([frequency*frequency-frequency for frequency in frequency_table])/(N*N-N)
        # Calculate and store the index of coincidence for this keywordlength
        coincidences.append(total_coincidence/keywordlength)
    # Write keywordlengths and corresponding data to a file
    f = open(filename, 'a')
    for i in range(2, upper_search_limit):
        f.write(str(i)+', '+str(coincidences[i-2])+'\n')
    f.close()

def kasiski_examination(ciphertext: str, upper_search_limit: int=50, filename: str='results.sty'):
    """
    Performs the Kasiski examination to find recurring trigrams and their distances, and stores the data in a file.

    Args:
        ciphertext (str): The ciphertext to analyse.
        upper_search_limit (int): The maximum keylength to test. Defaults to 50.
        filename (str): The name of the file to write the results to. Defaults to 'results.sty'.

    File format:
        CSV: keylength, number_of_divisible_distances
    """
    trigrams = dict()
    distances = []
    for i in range(len(ciphertext)-2):
        # Creating a dictionary of all trigrams with the frequencies of each of them
        if ciphertext[i:i+3] in trigrams:
            trigrams.update({ciphertext[i:i+3]:trigrams[ciphertext[i:i+3]]+1})
        else:
            trigrams.update({ciphertext[i:i+3]:1})
    for trigram in trigrams:
        # For each trigram, collecting the positions of each repeat, then collecting the distances between consecutive repeats
        positions = [match.start() for match in re.finditer(trigram, ciphertext)]
        for i in range(len(positions)-1):
            distances.append(positions[i+1]-positions[i])
    # For each keylength within the search limit:
    # Count number of distances divisible by the keylength
    # Scale by keylength
    # Write the keylength and corresponding data to a file 
    f = open(filename, 'a')
    for i in range(2, upper_search_limit):
        f.write(str(i)+', '+str(i*len(list(filter(lambda distance: distance % i == 0, distances))))+'\n')
    f.close()
    
def generalised_kasiski_examination(ciphertext:str, repeat_length: int=3, all_distances: bool=False, upper_search_limit: int=50, filename: str='results.sty'):
    """
    Performs a generalized Kasiski examination, allowing for a configurable substring length and for testing all distances between repetitions.

    Args:
        ciphertext (str): The ciphertext to analyse.
        repeat_length (int): The length of the repeating substrings to search for. Defaults to 3.
        all_distances (bool): If True, calculates all distances between all pairs of repetitions. Otherwise, only calculates consecutive distances. Defaults to False.
        upper_search_limit (int): The maximum key length to test. Defaults to 50.
        filename (str): The name of the file to write the results to. Defaults to 'results.sty'.

    File format:
        CSV: keylength, number_of_divisible_distances
    """
    substrings = dict()
    distances = []
    for i in range(len(ciphertext)-repeat_length+1):
        if ciphertext[i:i+repeat_length] in substrings:
            # Creating a dictionary of all substrings with the frequencies of each of them
            substrings.update({ciphertext[i:i+repeat_length]:substrings[ciphertext[i:i+repeat_length]]+1})
        else:
            substrings.update({ciphertext[i:i+repeat_length]:1})
    for substring in substrings:
        # For each substring, collecting the positions of each repeat
        positions = [match.start() for match in re.finditer(substring, ciphertext)]
        if all_distances:
            # Collecting all distances between repeats
            for i in range(len(positions)-1):
                for j in range(i+1,len(positions)):
                    distances.append(positions[j]-positions[i])
        else:
            # Collecting distances between consectutive repeats
            for i in range(len(positions)-1):
                distances.append(positions[i+1]-positions[i])
    # For each keylength within the search limit:
    # Count number of distances divisible by the keylength
    # Scale by keylength
    # Write the keylength and corresponding data to a file 
    f = open(filename, 'a')
    for i in range(2, upper_search_limit):
        f.write(str(i)+', '+str(i*len(list(filter(lambda distance: distance % i == 0, distances))))+'\n')
    f.close()

def final_decryption(keywordlength: int, ciphertext: str, alphabet: str=LATIN_ALPHABET, most_common_letter: str='E', filename: str='results.sty'):
    """
    Decrypts a Vigenère ciphertext using frequency analysis, assuming a known key length, and stores the results in a file.

    Args:
        keywordlength (int): The determined length of the keyword.
        ciphertext (str): The ciphertext to decrypt.
        alphabet (str): The alphabet used for encryption. Defaults to LATIN_ALPHABET.
        most_common_letter (str): The most common letter in the language. Defaults to 'E'.
        filename (str): The name of the file to write the key and plaintext to. Defaults to 'results.sty'.

    File format:
        'KEY: ' key
        'PLAINTEXT: ' plaintext
    Where the key has been determined through frequency analysis and the plaintext has been decrypted using the key
    """
    key = ''
    samples = []
    for j in range(keywordlength):
        # Splitting the ciphertext into samples
        samples.append(ciphertext[j::keywordlength])
    for sample in samples:
        # Applying frequency analysis on each sample to determine the shift
        frequencies = [sample.count(letter) for letter in alphabet]
        most_frequent_letter_index = frequencies.index(max(frequencies))
        key += alphabet[most_frequent_letter_index - alphabet.index(most_common_letter)]
    # Output the key and plaintext in a text file
    f = open(filename, 'a')
    f.write('KEY: '+key+'\n'+'PLAINTEXT: '+vig_decrypt(key=key, ciphertext=ciphertext, alphabet=alphabet))
    f.close()