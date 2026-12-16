from ndsl.dsl.gt4py import IJ, Field
from ndsl.dsl.typing import Int


THE_SEED_SIZE = 2
IntFieldIJ_Seed = Field[IJ, (Int, int(THE_SEED_SIZE))]
