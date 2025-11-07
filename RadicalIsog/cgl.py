from utilities import sqrt_Fp2, fourth_Fp2, eighth_Fp2


class CGL:
    def __init__(self, domain, chunk=1, block_size=324):
        assert block_size % chunk == 0
        self.domain = domain
        self.chunk = chunk
        self.block_size = block_size

    def __repr__(self):
        return f"CGL with domain = {self.domain}"

    def sqrt(self, x):
        return sqrt_Fp2(x)

    def fourth_root(self, x):
        return fourth_Fp2(x)

    def eighth_root(self, x):
        return eighth_Fp2(x)

    def advance(self, bits=None):
        pass

    def bit_string(self, message):
        r = self
        for x in range(0, len(message), self.chunk):
            bits = message[x : x + self.chunk]
            r = r.advance(bits)
        return r
    
    def advance_prime(self, bits=None):
        pass
    
    def bit_string_prime(self, message):
        r = self
        count = 0
        win_list =[]
        null_list =[]
        for x in range(0, len(message), self.chunk):
            bits = message[x : x + self.chunk]
            win_list.append(bits)
            r, level_2_null, splits = r.advance_prime(bits)
            null_list.append(level_2_null)
            count += 1
            if splits and x!=0 and previous_split == False:
                previous_split = splits
                return r, null_list, win_list, count
            previous_split = splits
        return r, None, None, count
    
    
    def pad_msg(self, msg):
        length_slot = 64
        assert self.block_size > length_slot

        length = len(msg)

        # Append the '1' at the most most significant bit:
        msg.append(1)

        # Pad with '0' bytes until the message's length in bits is block_size:
        r = len(msg) % self.block_size
        available = self.block_size - length_slot # Still have "available" positions can be padded.
        if r <= available:
            pad_len = available - r # Padding the rest positions.
        else:
            pad_len = 2 * self.block_size - r - length_slot # Need to go to the next block_size.
        pad = [0] * pad_len
        msg += pad

        # Transform the len(msg) into binary string. Ex: len(msg)=300 -> 100101100. Then padding it with [0]'s until the length 64, i.e., [0,0...,1,0,0,1,0,1,1,0,0]
        length_bits = [int(bit) for bit in bin(length)[2:]] 
        l = len(length_bits)
        length_bits = [0] * (length_slot - l) + length_bits
        msg += length_bits

        assert len(msg) % self.block_size == 0 # Ensure the padded msg is a multiple of block_size.
        return msg

    def to_hash():
        pass
    
    def hash(self, bits):
        # Pad the message
        bits = self.pad_msg(bits[:])
        # Compute the CGL hash
        r = self.bit_string(bits)
        return r.to_hash()

    def WhetherSplitting(self, bits):
        # Pad the message
        bits = self.pad_msg(bits[:])
        # Compute the CGL hash
        r , null_list , win_list, count = self.bit_string_prime(bits)
        return r, null_list, win_list, count
    
    def WhetherSplitting_without_padding(self, bits):
        # Compute the CGL hash with the given bits
        r , null_list , win_list, count = self.bit_string_prime(bits)
        return r, null_list, win_list, count