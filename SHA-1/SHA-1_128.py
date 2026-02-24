import struct
from projectq import MainEngine
from projectq.backends import ClassicalSimulator, ResourceCounter
from projectq.ops import (
    Measure,
    H,
    All,
    Toffoli,
    CNOT,
    X,
    Swap,
    T,
    Tdag,
)
from projectq.meta import Loop, Compute, Uncompute, Control, Dagger
import math
from math import log2, floor

global resource_check
global TD
TD = 0

# classic to quantum conversion function
def classictoquantum(eng, const, q):
    for i in range(len(q)):
        if (const & 1 == 1):
            X | q[i]
        const = const >> 1

def left_rotate_32(bit_array, s):
    rotated = []
    for i in range(32):
        rotated.append(bit_array[(i - s) % 32])
    return rotated

def right_rotate_32(bit_array, s):
    rotated = []
    for i in range(32):
        rotated.append(bit_array[(i + s) % 32])
    return rotated

def w(n):
    return n - sum(int(math.floor(n / (math.pow(2, i)))) for i in range(1, int(math.log2(n)) + 1))

def l(n, t):
    return int(math.floor(n / (math.pow(2, t))))

def InDraper_adder_nocarry(eng, a, b, anc):
    n = len(b)
    # N = len(b)
    # n = N - 1
    length = n - w(n) - floor(log2(n))
    ancilla1 = anc[:n]
    ancilla2 = anc[n:n + length]

    # length = n - w(n) - floor(log2(n))
    # ancilla1 = anc[:n]
    # ancilla2 = anc[n:n + length]
    for i in range(n - 1):
        if TD == 2:
            toffoli_gate_new(a[i], b[i], ancilla1[i])
        else:
            toffoli_gate(a[i], b[i], ancilla1[i])

    for i in range(n):
        CNOT | (a[i], b[i])

    idx = 0
    tmp = 0
    for t in range(1, int(log2(n))):
        pre = tmp
        for m in range(1, l(n, t)):
            if t == 1:
                if TD == 2:
                    toffoli_gate_new(b[2 * m], b[2 * m + 1], ancilla2[idx])
                else:
                    toffoli_gate(b[2 * m], b[2 * m + 1], ancilla2[idx])
            else:
                if TD == 2:
                    toffoli_gate_new(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx])
                else:
                    toffoli_gate(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx])
            if m == 1:
                tmp = idx
            idx += 1

    pre = 0
    idx = 0
    for t in range(1, int(log2(n)) + 1):
        for m in range(l(n, t)):
            target = int(pow(2, t) * (m + 1)) - 1  # 기존 타깃
            if target == n - 1:
                # 최상위 캐리 c_n을 만드는 쓰기이므로 스킵 (and_idx 증가 금지)
                continue

            if t == 1:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], b[2 * m + 1],
                                 ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], b[2 * m + 1],
                                 ancilla1[target])
            else:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], ancilla2[idx + 2 * m],
                                 ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], ancilla2[idx + 2 * m],
                                 ancilla1[target])

        if t != 1:
            pre = pre + l(n, t - 1) - 1
            idx = pre

    if int(log2(n)) - 1 == int(log2(2 * n / 3)):
        iters = l(n, int(log2(n)) - 1) - 1
    else:
        iters = 0
    pre = 0
    for t in range(int(log2(2 * n / 3)), 0, -1):
        for m in range(1, l((n - pow(2, t - 1)), t) + 1):
            target = int(pow(2, t) * m + pow(2, t - 1)) - 1
            if target == n - 1:
                continue

            if t == 1:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m) - 1], b[2 * m],
                                 ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m) - 1], b[2 * m],
                                 ancilla1[target])
            else:
                if m == 1:
                    iters += l(n, t - 1) - 1
                    pre = length - 1 - iters
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m) - 1],
                                 ancilla2[pre + 2 * m], ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m) - 1],
                                 ancilla2[pre + 2 * m], ancilla1[target])

    pre = 0
    iters = l(n, int(log2(n)) - 1) - 1
    iter2 = 0
    idx = 0
    for t in reversed(range(1, int(log2(n)))):
        for m in range(1, l(n, t)):
            if t == 1:
                if TD == 2:
                    toffoli_gate_new(b[2 * m], b[2 * m + 1], ancilla2[m - t])
                else:
                    toffoli_gate(b[2 * m], b[2 * m + 1], ancilla2[m - t])
            else:
                if m == 1:
                    iters += l(n, t - 1) - 1
                    pre = length - iters
                    iter2 += (l(n, t) - 1)
                    idx = length - iter2
                if TD == 2:
                    toffoli_gate_new(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx - 1 + m])
                else:
                    toffoli_gate(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx - 1 + m])

    for i in range(1, n):
        CNOT | (ancilla1[i - 1], b[i])
    for i in range(n - 1):
        X | b[i]
    for i in range(1, n - 1):
        CNOT | (a[i], b[i])

    iters = 0
    pre = 0
    idx = 0
    for t in range(1, int(log2(n - 1))):
        if t > 1:
            pre = iters
            iters += l(n, t - 1) - 1
            idx = iters
        for m in range(1, l(n - 1, t)):
            if t == 1:
                if TD == 2:
                    toffoli_gate_new(b[2 * m], b[2 * m + 1], ancilla2[idx])
                else:
                    toffoli_gate(b[2 * m], b[2 * m + 1], ancilla2[idx])
                idx += 1
            else:
                if TD == 2:
                    toffoli_gate_new(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx])
                else:
                    toffoli_gate(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx])
                idx += 1

    pre = 0
    for t in reversed(range(int(log2(2 * (n - 1) / 3)), 0, -1)):
        idx2 = pre
        for m in range(1, l(((n - 1) - pow(2, t - 1)), t) + 1):
            target = int(pow(2, t) * m + pow(2, t - 1)) - 1
            if target == n - 1:
                continue

            if t == 1:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m) - 1], b[2 * m],
                                 ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m) - 1], b[2 * m],
                                 ancilla1[target])
            else:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m) - 1],
                                 ancilla2[idx2 - 1 + 2 * m], ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m) - 1],
                                 ancilla2[idx2 - 1 + 2 * m], ancilla1[target])
                if m == 1:
                    pre += l(n, t - 1) - 1

    pre = 0
    idx_t = int(log2(n))
    if int(log2(n)) != int(log2(n - 1)):
        iters = l(n, idx_t - 1) - 1
        idx_t -= 1
    else:
        iters = 0
    for t in reversed(range(1, int(log2(n - 1)) + 1)):
        for m in range(l(n - 1, t)):
            target = int(pow(2, t) * (m + 1)) - 1
            if target == n - 1:
                continue

            if t == 1:
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], b[2 * m + 1],
                                 ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1], b[2 * m + 1],
                                 ancilla1[target])
            else:
                if m == 0:
                    iters += l(n, idx_t - 1) - 1
                    pre = length - iters
                    idx_t -= 1
                if TD == 2:
                    toffoli_gate_new(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1],
                                 ancilla2[pre - 1 + 2 * m + 1], ancilla1[target])
                else:
                    toffoli_gate(ancilla1[int(pow(2, t) * m + pow(2, t - 1)) - 1],
                                 ancilla2[pre - 1 + 2 * m + 1], ancilla1[target])

    pre = 0
    idx_t = int(log2(n)) - 1
    if int(log2(n)) != int(log2(n - 1)):
        iters = l(n, idx_t) - 1 + l(n, idx_t - 1) - 1
        iter2 = l(n, idx_t) - 1
        idx_t -= 1
    else:
        iters = l(n, idx_t) - 1
        iter2 = 0
    for t in reversed(range(1, int(log2(n - 1)))):
        for m in range(1, l(n - 1, t)):
            if t == 1:
                if TD == 2:
                    toffoli_gate_new(b[2 * m], b[2 * m + 1], ancilla2[m - t])
                else:
                    toffoli_gate(b[2 * m], b[2 * m + 1], ancilla2[m - t])
            else:
                if m == 1:
                    iters += l(n, idx_t - 1) - 1
                    pre = length - iters
                    iter2 += l(n, idx_t) - 1
                    idx = length - iter2
                    idx_t -= 1
                if TD == 2:
                    toffoli_gate_new(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx - 1 + m])
                else:
                    toffoli_gate(ancilla2[pre - 1 + 2 * m], ancilla2[pre - 1 + 2 * m + 1], ancilla2[idx - 1 + m])

    for i in range(1, n - 1):
        CNOT | (a[i], b[i])
    for i in range(n - 1):
        if TD == 2:
            toffoli_gate_new(a[i], b[i], ancilla1[i])
        else:
            toffoli_gate(a[i], b[i], ancilla1[i])
    for i in range(n - 1):
        X | b[i]

def toffoli_gate_new(a, b, c):
    if TD == 2:
        Tdag | a
        Tdag | b
        H | c
        CNOT | (c, a)
        T | a
        CNOT | (b, c)
        CNOT | (b, a)
        T | c
        Tdag | a
        CNOT | (b, c)
        CNOT | (c, a)
        T | a
        Tdag | c
        CNOT | (b, a)
        H | c
    elif (resource_check == 1):
        Tdag | a
        Tdag | b
        H | c
        CNOT | (c, a)
        T | a
        CNOT | (b, c)
        CNOT | (b, a)
        T | c
        Tdag | a
        CNOT | (b, c)
        CNOT | (c, a)
        T | a
        Tdag | c
        CNOT | (b, a)
        H | c
    else:
        Toffoli | (a, b, c)

def toffoli_gate(a, b, c, ancilla = 0, mode=True):
    if(TD == 1):
        Tdag | a
        Tdag | b
        H | c
        CNOT | (c, a)
        T | a
        CNOT | (b, c)
        CNOT | (b, a)
        T | c
        Tdag | a
        CNOT | (b, c)
        CNOT | (c, a)
        T | a
        Tdag | c
        CNOT | (b, a)
        H | c
    elif (resource_check == 1):
        Tdag | a
        Tdag | b
        H | c
        CNOT | (c, a)
        T | a
        CNOT | (b, c)
        CNOT | (b, a)
        T | c
        Tdag | a
        CNOT | (b, c)
        CNOT | (c, a)
        T | a
        Tdag | c
        CNOT | (b, a)
        H | c
    else:
        Toffoli | (a, b, c)

def Toffoli_gate(eng, a, b, c):
    if (resource_check):
        Tdag | a
        Tdag | b
        H | c
        CNOT | (c, a)
        T | a
        CNOT | (b, c)
        CNOT | (b, a)
        T | c
        Tdag | a
        CNOT | (b, c)
        CNOT | (c, a)
        T | a
        Tdag | c
        CNOT | (b, a)
        H | c
    else:
        Toffoli | (a, b, c)

def Toffoli_32(eng, a, b, c):
    for i in range(32):
        Toffoli_gate(eng, a[i], b[i], c[i])

def copy_32(eng, a, b):
    for i in range(32):
        CNOT | (a[i], b[i])

def Function_F(eng, b, c, d):
    copy_32(eng, d, c)
    Toffoli_32(eng, b, c, d)

def Function_Maj(eng, b, c, d):
    copy_32(eng, d, c)
    copy_32(eng, d, b)
    Toffoli_32(eng, b, c, d)

def Function_H(eng, b, c, d):

    copy_32(eng, b, d)
    copy_32(eng, c, d)


def FunctionF3(result, b, c, d, temp):
    # (B AND C) OR (B AND D) OR (C AND D)
    for i in range(0, 32):
        CNOT | (c[i], temp[i])
        CNOT | (d[i], temp[i])
        Toffoli | (b[i], temp[i], result[i])
        CNOT | (c[i], temp[i])
        CNOT | (d[i], temp[i])
        Toffoli | (c[i], d[i], temp[i])
        CNOT | (temp[i], result[i])
        Toffoli | (c[i], d[i], temp[i])

def print_state(eng, b, n):
    All(Measure) | b
    print('0x', end='')
    print_hex(eng, b, n)
    print('\n')

def print_hex(eng, qubits, n):
    for i in reversed(range(n)):
        temp = 0
        temp = temp + int(qubits[4 * i + 3]) * 8
        temp = temp + int(qubits[4 * i + 2]) * 4
        temp = temp + int(qubits[4 * i + 1]) * 2
        temp = temp + int(qubits[4 * i])

        temp = hex(temp)
        y = temp.replace("0x", "")
        print(y, end='')

def Round_constant_XOR(eng, k, rc, bit):
    for i in range(bit):
        if (rc >> i & 1):
            X | k[i]

def sha1(eng):

    a = eng.allocate_qureg(32)
    b = eng.allocate_qureg(32)
    c = eng.allocate_qureg(32)
    d = eng.allocate_qureg(32)
    e = eng.allocate_qureg(32)
    k = eng.allocate_qureg(32)

    anc1 = eng.allocate_qureg(58)
    anc2 = eng.allocate_qureg(58)

    W0 = eng.allocate_qureg(32)
    W1 = eng.allocate_qureg(32)
    W2 = eng.allocate_qureg(32)
    W3 = eng.allocate_qureg(32)
    W4 = eng.allocate_qureg(32)
    W5 = eng.allocate_qureg(32)
    W6 = eng.allocate_qureg(32)
    W7 = eng.allocate_qureg(32)
    W8 = eng.allocate_qureg(32)
    W9 = eng.allocate_qureg(32)
    W10 = eng.allocate_qureg(32)
    W11 = eng.allocate_qureg(32)
    W12 = eng.allocate_qureg(32)
    W13 = eng.allocate_qureg(32)
    W14 = eng.allocate_qureg(32)
    W15 = eng.allocate_qureg(32)

    q_h0 = eng.allocate_qureg(32)
    q_h1 = eng.allocate_qureg(32)
    q_h2 = eng.allocate_qureg(32)
    q_h3 = eng.allocate_qureg(32)
    q_h4 = k


    Ww = (W0, W1, W2, W3, W4, W5, W6, W7, W8, W9, W10, W11, W12, W13, W14, W15)
    Ww = list(Ww)

    Round_constant_XOR(eng, W0, 0x0a0b0c0d, 32)
    Round_constant_XOR(eng, W1, 0x0e0f0001, 32)
    Round_constant_XOR(eng, W2, 0x02030405, 32)
    Round_constant_XOR(eng, W3, 0x06070809, 32)
    Round_constant_XOR(eng, W4, 0x80000000, 32)
    Round_constant_XOR(eng, W15, 0x00000080, 32)

    h0 = 0x67452301
    h1 = 0xEFCDAB89
    h2 = 0x98BADCFE
    h3 = 0x10325476
    h4 = 0xC3D2E1F0

    Round_constant_XOR(eng, a, h0, 32)
    Round_constant_XOR(eng, b, h1, 32)
    Round_constant_XOR(eng, c, h2, 32)
    Round_constant_XOR(eng, d, h3, 32)
    Round_constant_XOR(eng, e, h4, 32)

    Round_constant_XOR(eng, q_h0, h0, 32)
    Round_constant_XOR(eng, q_h1, h1, 32)
    Round_constant_XOR(eng, q_h2, h2, 32)
    Round_constant_XOR(eng, q_h3, h3, 32)

    for rounds in range(80):
        if (0 <= rounds <= 19):
            if(rounds == 0):
                k_c = 0x5A827999
                Round_constant_XOR(eng, k, k_c, 32)
            with Compute(eng):
                Function_F(eng, b, c, d)

        elif (20 <= rounds <= 39):
            if (rounds == 20):
                Round_constant_XOR(eng, k, k_c, 32)
                k_c = 0x6ED9EBA1
                Round_constant_XOR(eng, k, k_c, 32)
            with Compute(eng):
                Function_H(eng, b, c, d)

        elif (40 <= rounds <= 59):
            if (rounds == 40):
                Round_constant_XOR(eng, k, k_c, 32)
                k_c = 0x8F1BBCDC
                Round_constant_XOR(eng, k, k_c, 32)
            with Compute(eng):
                Function_Maj(eng, b, c, d)
        else:
            if (rounds == 60):
                Round_constant_XOR(eng, k, k_c, 32)
                k_c = 0xCA62C1D6
                Round_constant_XOR(eng, k, k_c, 32)
            with Compute(eng):
                Function_H(eng, b, c, d)

        if (rounds >= 16):
            copy_32(eng, Ww[(13 + rounds) % 16], Ww[rounds % 16])
            copy_32(eng, Ww[(8 + rounds) % 16], Ww[rounds % 16])
            copy_32(eng, Ww[(2 + rounds) % 16], Ww[rounds % 16])
            Ww[rounds % 16] = left_rotate_32(Ww[rounds % 16], 1)

        InDraper_adder_nocarry(eng, d, e, anc1) #  f = f + a(rotated)

        a = left_rotate_32(a, 5)
        with Compute(eng):
            InDraper_adder_nocarry(eng, a, k, anc2)  # = e + a(rotated)
        a = right_rotate_32(a, 5)

        InDraper_adder_nocarry(eng, k, e, anc2)

        if (rounds <= 4 or rounds >= 15 ):
            InDraper_adder_nocarry(eng, Ww[rounds % 16], e, anc1)

        Uncompute(eng)  # Reverse b, c, d,
        Uncompute(eng)

        temp  = a
        a = e
        e = d
        d = c
        c = left_rotate_32(b, 30)
        b = temp

        if (resource_check != 1):
            print('Rounds ', rounds)
            print_state(eng, a, 8)
            print_state(eng, b, 8)
            print_state(eng, c, 8)
            print_state(eng, d, 8)
            print_state(eng, e, 8)

    Round_constant_XOR(eng, q_h4, k_c, 32)
    Round_constant_XOR(eng, q_h4, h4, 32)
    InDraper_adder_nocarry(eng, a, q_h0, anc1)  # = e + a(rotated)
    InDraper_adder_nocarry(eng, b, q_h1, anc1)  # = e + a(rotated)
    InDraper_adder_nocarry(eng, c, q_h2, anc2)  # = e + a(rotated)
    InDraper_adder_nocarry(eng, d, q_h3, anc2)  # = e + a(rotated)
    InDraper_adder_nocarry(eng, e, q_h4, anc2)  # = e + a(rotated)

    if (resource_check != 1):
        print('Result ', rounds)
        print_state(eng, q_h0, 8)
        print_state(eng, q_h1, 8)
        print_state(eng, q_h2, 8)
        print_state(eng, q_h3, 8)
        print_state(eng, q_h4, 8)


resource_check = 0
TD = 0
Simulate = ClassicalSimulator()
eng = MainEngine(Simulate)
sha1(eng)

resource_check = 0
TD = 0
print('Estimate cost...')
Resource = ResourceCounter()
eng = MainEngine(Resource)
sha1(eng)
print(Resource)
print('\n')
eng.flush()
