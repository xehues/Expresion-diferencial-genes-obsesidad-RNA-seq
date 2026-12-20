"""Verifica que los FASTQ gzip son válidos y están emparejados por ID."""

import argparse
import gzip
from itertools import zip_longest


def records(path, mate):
    with gzip.open(path, "rt") as handle:
        seen = set()

        while True:
            header = handle.readline()

            if not header:
                break

            sequence, plus, quality = (
                handle.readline().rstrip("\r\n")
                for _ in range(3)
            )

            if (
                not header.startswith("@")
                or not plus.startswith("+")
                or not sequence
                or len(sequence) != len(quality)
            ):
                raise ValueError(
                    f"Registro FASTQ inválido: {path}"
                )

            name = header.split()[0].removeprefix("@")

            # Comprobar que la lectura pertenece al archivo correcto
            if not name.endswith(f"/{mate}"):
                raise ValueError(
                    f"Lectura incorrecta en R{mate}: {name}"
                )

            # Eliminar el sufijo y comparar los identificadores
            name = name[:-2]

            if name in seen:
                raise ValueError(
                    f"Identificador repetido: {path}: {name}"
                )

            seen.add(name)

            yield name, (
                header,
                sequence + "\n",
                plus + "\n",
                quality + "\n"
            )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("r1")
    parser.add_argument("r2")

    parser.add_argument(
        "--shuffle-to",
        nargs=2
    )

    args = parser.parse_args()

    pairs = []
    count = 0

    for a, b in zip_longest(
        records(args.r1, 1),
        records(args.r2, 2)
    ):

        if a is None or b is None or a[0] != b[0]:
            raise ValueError(
                f"Pareja desincronizada en registro {count + 1}"
            )

        count += 1

        if args.shuffle_to:
            pairs.append((a[1], b[1]))

    if count == 0:
        raise ValueError("No hay ninguna pareja válida")

    if args.shuffle_to:

        import random

        random.Random(42).shuffle(pairs)

        with gzip.open(args.shuffle_to[0], "wt") as out1, \
             gzip.open(args.shuffle_to[1], "wt") as out2:

            for a, b in pairs:
                out1.writelines(a)
                out2.writelines(b)

    print(f"{count} parejas correctas: {args.r1}")


if __name__ == "__main__":
    main()
