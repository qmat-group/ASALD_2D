import sys
import os
sys.path.append(os.path.dirname(os.path.dirname(__file__)))

from adsorption import atom_distance_pbc, check_overlap_pbc


class NguyenTu:
    def __init__(self, x, y, ban_kinh=1.0):
        self.x = x
        self.y = y
        self.radius = ban_kinh


class PhanTu:
    def __init__(self, atom):
        self.atoms = [atom]

# Biến thống kê kết quả test

tong_test = 0
test_dung = 0


def bao_cao(ten_test, dieu_kien):
    global tong_test, test_dung
    tong_test += 1

    if dieu_kien:
        print(f"[PASS] {ten_test}")
        test_dung += 1
    else:
        print(f"[FAIL] {ten_test}")


# TEST 1
# Kiểm tra khoảng cách qua biên tuần hoàn

def test_khoang_cach_qua_bien():

    print("\nTEST 1: Khoảng cách qua biên tuần hoàn")

    Lx, Ly = 10.0, 10.0

    a1 = NguyenTu(0.5, 5.0)
    a2 = NguyenTu(9.5, 5.0)

    d = atom_distance_pbc(a1, a2, Lx, Ly)

    print("Khoảng cách mong đợi :", 1.0)
    print("Khoảng cách tính được :", d)

    bao_cao(
        "Tính khoảng cách qua biên",
        abs(d - 1.0) < 1e-6
    )

# TEST 2
# Kiểm tra overlap qua biên tuần hoàn

def test_overlap_qua_bien():

    print("\nTEST 2: Overlap qua biên tuần hoàn")

    Lx, Ly = 10.0, 10.0

    a1 = NguyenTu(0.5, 5.0, 1.0) #(x,y,bán kính)
    a2 = NguyenTu(9.6, 5.0, 1.0)

    m1 = PhanTu(a1)
    m2 = PhanTu(a2)

    overlap = check_overlap_pbc(m1, m2, Lx, Ly)

    print("Kết quả mong đợi :", True)
    print("Kết quả tính được :", overlap)

    bao_cao(
        "Phát hiện overlap qua biên",
        overlap is True
    )

# TEST 3
# Kiểm tra trường hợp không overlap
def test_khong_overlap():

    print("\nTEST 3: Không overlap")

    Lx, Ly = 10.0, 10.0

    a1 = NguyenTu(1.0, 1.0, 1.0)
    a2 = NguyenTu(5.0, 5.0, 1.0)

    m1 = PhanTu(a1)
    m2 = PhanTu(a2)

    overlap = check_overlap_pbc(m1, m2, Lx, Ly)

    print("Kết quả mong đợi :", False)
    print("Kết quả tính được :", overlap)

    bao_cao(
        "Phát hiện không overlap",
        overlap is False
    )


if __name__ == "__main__":

    print("KIỂM TRA BIÊN TUẦN HOÀN (PBC)")

    test_khoang_cach_qua_bien()
    test_overlap_qua_bien()
    test_khong_overlap()

  