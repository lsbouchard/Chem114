"""Run each worked example with the data shipped in this chapter."""

from importlib import import_module


def main():
    for station in "C4 C5 C6 CV S2 S3 S4 S6 S7 S8 T4 T9 T10".split():
        for part in "abc":
            name = "bench" + station + part
            print(name)
            import_module(name).main()


if __name__ == "__main__":
    main()
