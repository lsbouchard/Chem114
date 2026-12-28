"""Chemistry 114 · benchS3b · S3"""

from station114 import station114


def main():
    d = station114("S3")
    print(d.fit[:3], (max(d.s) / min(d.s)) ** 2)


if __name__ == "__main__":
    main()
