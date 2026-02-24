from projectq import MainEngine
from projectq.ops import H, CNOT, Measure, Toffoli, X, All, Swap, T, Tdag
from projectq.backends import ResourceCounter, ClassicalSimulator
from projectq.meta import Loop, Compute, Uncompute, Control
import math
# from Test import Round_constant_XOR
from math import log2, floor

def main(eng):

    a = eng.allocate_qureg(32)
    b = eng.allocate_qureg(32)
    c = eng.allocate_qureg(32)
    d = eng.allocate_qureg(32)
    f1 = eng.allocate_qureg(32)
    f2 = eng.allocate_qureg(32)

    anc1 = eng.allocate_qureg(58)
    anc2 = eng.allocate_qureg(58)
    X0 = eng.allocate_qureg(32)
    X1 = eng.allocate_qureg(32)
    X2 = eng.allocate_qureg(32)
    X3 = eng.allocate_qureg(32)
    X4 = eng.allocate_qureg(32)
    X5 = eng.allocate_qureg(32)
    X6 = eng.allocate_qureg(32)
    X7 = eng.allocate_qureg(32)
    Xx = (X0, X1, X2, X3, X4, X5, X6, X7)

    T = [int(abs(math.sin(i + 1)) * (2 ** 32)) & 0xFFFFFFFF for i in range(64)]
    S = (
            [7, 12, 17, 22] * 4 +
            [5, 9, 14, 20] * 4 +
            [4, 11, 16, 23] * 4 +
            [6, 10, 15, 21] * 4
    )
    A = 0x67452301
    B = 0xEFCDAB89
    C = 0x98BADCFE
    D = 0x10325476

    Round_constant_XOR(eng, a, A, 32)
    Round_constant_XOR(eng, b, B, 32)
    Round_constant_XOR(eng, c, C, 32)
    Round_constant_XOR(eng, d, D, 32)

    Round_constant_XOR(eng, X0, 0x61616161, 32)
    Round_constant_XOR(eng, X1, 0x61616161, 32)
    Round_constant_XOR(eng, X2, 0x61616161, 32)
    Round_constant_XOR(eng, X3, 0x61616161, 32)
    Round_constant_XOR(eng, X4, 0x61616161, 32)
    Round_constant_XOR(eng, X5, 0x61616161, 32)
    Round_constant_XOR(eng, X6, 0x61616161, 32)
    Round_constant_XOR(eng, X7, 0x61616161, 32)

    for rounds in range (64):
        if (rounds <= 15):
            g = rounds
            with Compute(eng):
                Function_F(eng, b, c, d)
        elif (rounds <= 31):
            g = (5 * rounds + 1) % 16
            with Compute(eng):
                Function_G(eng, b, c, d)
        elif (rounds <= 47):
            g = (3 * rounds + 5) % 16
            with Compute(eng):
                Function_H(eng, b, c, d)
        else:
            g = (7 * rounds) % 16
            with Compute(eng):
                Function_I(eng, b, c, d)

        if (rounds <= 15):
            InDraper_adder_nocarry(eng, d, a, anc1)  # a = a + f1
        elif (rounds <= 31):
            InDraper_adder_nocarry(eng, c, a, anc1)  # a = a + f1
        elif (rounds <= 47):
            InDraper_adder_nocarry(eng, d, a, anc1)  # a = a + f1
        else:
            InDraper_adder_nocarry(eng, c, a, anc1)  # a = a + f1

        # Reverse: Clean b_copy, f1, f1
        Uncompute(eng)

        Round_constant_XOR(eng, f2, T[rounds], 32)  # b_copy = T

        if(g <= 7):
            with Compute(eng):
                InDraper_adder_nocarry(eng, Xx[g], f2, anc2) # T(b_copy) = X + T(b_copy)
        elif(g == 8):
            with Compute(eng):
                Round_constant_XOR(eng, f1, 0x80, 32)
                InDraper_adder_nocarry(eng, f1, f2, anc2) # T(b_copy) = X + T(b_copy)
        elif(g == 14):
            with Compute(eng):
                Round_constant_XOR(eng, f1, 0x100, 32)
                InDraper_adder_nocarry(eng, f1, f2, anc2) # T(b_copy) = X + T(b_copy)

        InDraper_adder_nocarry(eng, f2, a, anc1)  # a = a + f1 + T(b_copy) + X

        a = left_rotate_32(a, S[rounds])

        InDraper_adder_nocarry(eng, b, a, anc1)  # b = b + temp (a + f1 + T(b_copy) + X)

        # Clean b_copy (reverse)
        if (g <= 7 or g == 8 or g == 14):
            Uncompute(eng)
        Round_constant_XOR(eng, f2, T[rounds], 32)

        temp_b = b
        b = a
        a = d
        d = c
        c = temp_b

    A_new = f1
    B_new = f2

    with Compute(eng):
        Round_constant_XOR(eng, A_new, A, 32)
        Round_constant_XOR(eng, B_new, B, 32)

    InDraper_adder_nocarry(eng, A_new, a, anc1)
    InDraper_adder_nocarry(eng, B_new, b, anc2)

    Uncompute(eng)

    C_new = f1
    D_new = f2

    Round_constant_XOR(eng, C_new, C, 32)
    Round_constant_XOR(eng, D_new, D, 32)

    InDraper_adder_nocarry(eng, C_new, c, anc1)
    InDraper_adder_nocarry(eng, D_new, d, anc2)

    if (resource_check != 1):
        print('Result:')
        print_state(eng, a, 8)
        print_state(eng, b, 8)
        print_state(eng, c, 8)
        print_state(eng, d, 8)

def Toffoli_32(eng, a, b, c):
    for i in range(32):
        Toffoli_gate(eng, a[i], b[i], c[i])

def left_rotate_32(bit_array, s):
    rotated = []
    for i in range(32):
        rotated.append(bit_array[(i - s) % 32])
    return rotated

def copy_32(eng, a, b):
    for i in range(32):
        CNOT | (a[i], b[i])

def Function_F(eng, b, c, d):
    copy_32(eng, d, c)
    Toffoli_32(eng, b, c, d)

def Function_G(eng, b, c, d):
    copy_32(eng, c, b)
    Toffoli_32(eng, d, b, c)

def Function_H(eng, b, c, d):

    # f = b ^ c ^ d
    copy_32(eng, b, d)
    copy_32(eng, c, d)

def Function_I(eng, b, c, d):

    All(X) | b
    Toffoli_32(eng, b, d, c)
    All(X) | c

def OR_gate(eng, a, b, c):
    All(X) | a
    All(X) | b
    Toffoli_32(eng, a, b, c)
    All(X) | c

def Toffoli_gate(eng, a, b, c):
    # if (resource_check):
    #     Tdag | a
    #     Tdag | b
    #     H | c
    #     CNOT | (c, a)
    #     T | a
    #     CNOT | (b, c)
    #     CNOT | (b, a)
    #     T | c
    #     Tdag | a
    #     CNOT | (b, c)
    #     CNOT | (c, a)
    #     T | a
    #     Tdag | c
    #     CNOT | (b, a)
    #     H | c
    # else:
    Toffoli | (a, b, c)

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
    else:
        Toffoli | (a, b, c)

global resource_check
global TD
resource_check = 0
TD = 0
Simulate = ClassicalSimulator()
eng = MainEngine(Simulate)
main(eng)

resource_check = 1
TD = 0
print('Estimate cost...')
Resource = ResourceCounter()
eng = MainEngine(Resource)
main(eng)
print(Resource)
print('\n')
eng.flush()


########################
