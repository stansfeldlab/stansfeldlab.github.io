# Assembly sweep, 2026-12-25

10226 entries checked against the chains of their deposited biological assembly (tools/memprotmd-assembly/sweep.py); 22 could not be checked.

| Group | Entries | What it means |
|---|---|---|
| rebuild | 180 | at most 12 chains in the assembly and 2 or more missing: worth rebuilding from a template |
| check first | 285 | one chain missing, often a partner the builds drop on purpose |
| too large | 51 | capsids, filamentous phage, photosystem supercomplexes: not one bilayer |
| judgement | 157 | matches its own deposition but smaller than other structures of the same protein |

## rebuild (180)

| Protein (UniProt) | Entries | Example | Simulated | Deposited assembly |
|---|---|---|---|---|
| P09152,P11349,P11350 | 8 | [1Q16](https://www.rcsb.org/structure/1Q16) | 3 | 6 |
| Q6J5N4 | 8 | [5KOM](https://www.rcsb.org/structure/5KOM) | 2 | 4 |
| P02945 | 7 | [1C8R](https://www.rcsb.org/structure/1C8R) | 1 | 3 |
| A8EVM5 | 7 | [6C1E](https://www.rcsb.org/structure/6C1E) | 2 | 4 |
| P31224 | 6 | [1T9T](https://www.rcsb.org/structure/1T9T) | 1 | 3 |
| - | 6 | [3VY8](https://www.rcsb.org/structure/3VY8) | 1 | 3 |
| J9SQF3 | 6 | [8DDQ](https://www.rcsb.org/structure/8DDQ) | 4 | 8 |
| P60460,Q57817,Q60175 | 5 | [2YXQ](https://www.rcsb.org/structure/2YXQ) | 1 | 3 |
| P35439,Q00960 | 5 | [7TE9](https://www.rcsb.org/structure/7TE9) | 4 | 8 |
| P0A334 | 4 | [1JVM](https://www.rcsb.org/structure/1JVM) | 4 | 8 |
| Q16873 | 4 | [3LEO](https://www.rcsb.org/structure/3LEO) | 3 | 12 |
| P09391 | 4 | [3UBB](https://www.rcsb.org/structure/3UBB) | 1 | 3 |
| A0ABS1TD49 | 4 | [6WK5](https://www.rcsb.org/structure/6WK5) | 2 | 4 |
| P06008,P06009,P06010,P07173 | 3 | [1PRC](https://www.rcsb.org/structure/1PRC) | 4 | 8 |
| O59010 | 3 | [4OYE](https://www.rcsb.org/structure/4OYE) | 3 | 6 |
| Q7VYU0 | 3 | [5A40](https://www.rcsb.org/structure/5A40) | 2 | 4 |
| Q86V24 | 3 | [5LWY](https://www.rcsb.org/structure/5LWY) | 1 | 3 |
| P23895 | 3 | [7MGX](https://www.rcsb.org/structure/7MGX) | 2 | 4 |
| Q9GZC8 | 3 | [8HKE](https://www.rcsb.org/structure/8HKE) | 2 | 4 |
| P07014,P0AC41,P0AC44,P69054 | 2 | [1NEK](https://www.rcsb.org/structure/1NEK) | 4 | 8 |
| Q6J8I9 | 2 | [1SOR](https://www.rcsb.org/structure/1SOR) | 4 | 8 |
| P01019,P0ABE7,P50052 | 2 | [5XJM](https://www.rcsb.org/structure/5XJM) | 2 | 4 |
| P08183 | 2 | [6FN1](https://www.rcsb.org/structure/6FN1) | 1 | 3 |
| O60939,Q07699,Q15858 | 2 | [6J8G](https://www.rcsb.org/structure/6J8G) | 1 | 3 |
| Q8EHE6 | 2 | [6JKC](https://www.rcsb.org/structure/6JKC) | 1 | 4 |
| O67181,O67182 | 2 | [6M96](https://www.rcsb.org/structure/6M96) | 2 | 4 |
| C0HAK2 | 2 | [6M97](https://www.rcsb.org/structure/6M97) | 1 | 3 |
| A0A5P9VSM6,P42212 | 2 | [7FHK](https://www.rcsb.org/structure/7FHK) | 2 | 4 |
| P25574,P36039,P39543,P40540,P47133,P53073,Q12025,Q12431 | 2 | [7KRA](https://www.rcsb.org/structure/7KRA) | 8 | 10 |
| P0A0J7 | 2 | [7LO7](https://www.rcsb.org/structure/7LO7) | 1 | 3 |
| P0A903,P0A937,P0A940,P0AC02,P77774 | 2 | [7NCS](https://www.rcsb.org/structure/7NCS) | 5 | 7 |
| A0A7X9ZJZ3,P01857,Q7Z3Y4 | 2 | [7PHQ](https://www.rcsb.org/structure/7PHQ) | 2 | 6 |
| P47865 | 1 | [1J4N](https://www.rcsb.org/structure/1J4N) | 4 | 8 |
| P08842 | 1 | [1P49](https://www.rcsb.org/structure/1P49) | 1 | 3 |
| Q9RP17 | 1 | [1P4T](https://www.rcsb.org/structure/1P4T) | 1 | 3 |
| P0A921 | 1 | [1QD6](https://www.rcsb.org/structure/1QD6) | 2 | 4 |
| P0A917 | 1 | [1QJ9](https://www.rcsb.org/structure/1QJ9) | 1 | 6 |
| P04191 | 1 | [1WPG](https://www.rcsb.org/structure/1WPG) | 1 | 4 |
| G1UBD1,O05111,Q607G3 | 1 | [1YEW](https://www.rcsb.org/structure/1YEW) | 3 | 9 |
| P0C0Y7,P0C0Y8,P0C0Y9 | 1 | [1Z9K](https://www.rcsb.org/structure/1Z9K) | 3 | 6 |
| ... | 54 more | | | |

## check first (285)

| Protein (UniProt) | Entries | Example | Simulated | Deposited assembly |
|---|---|---|---|---|
| O67854 | 25 | [2Q72](https://www.rcsb.org/structure/2Q72) | 1 | 2 |
| P0ABE7,P59768,P62873,P63096 | 7 | [7CMU](https://www.rcsb.org/structure/7CMU) | 4 | 5 |
| P48632 | 6 | [2W16](https://www.rcsb.org/structure/2W16) | 1 | 2 |
| P07700 | 5 | [2Y00](https://www.rcsb.org/structure/2Y00) | 1 | 2 |
| P0ABE7 | 5 | [4JKV](https://www.rcsb.org/structure/4JKV) | 1 | 2 |
| Q3J125,Q3J126 | 5 | [4P00](https://www.rcsb.org/structure/4P00) | 2 | 3 |
| P13569 | 5 | [5UAK](https://www.rcsb.org/structure/5UAK) | 1 | 2 |
| P35613,P53985 | 5 | [6LYY](https://www.rcsb.org/structure/6LYY) | 1 | 2 |
| P14906,P32915,P33754,P35179,P39742,P52870 | 5 | [7KAI](https://www.rcsb.org/structure/7KAI) | 6 | 7 |
| P02699 | 4 | [1HZX](https://www.rcsb.org/structure/1HZX) | 1 | 2 |
| P02945 | 4 | [3UTV](https://www.rcsb.org/structure/3UTV) | 1 | 2 |
| P00720 | 4 | [4DAJ](https://www.rcsb.org/structure/4DAJ) | 1 | 2 |
| P43220,P59768,P62873,P63092 | 4 | [6X19](https://www.rcsb.org/structure/6X19) | 4 | 5 |
| P59768,P62873,P63096,Q99835 | 4 | [6XBJ](https://www.rcsb.org/structure/6XBJ) | 4 | 5 |
| P08913,P09471,P59768,P62873 | 4 | [7EJ0](https://www.rcsb.org/structure/7EJ0) | 4 | 5 |
| D9IEF7,P59768,P62873,P63096 | 4 | [7EVY](https://www.rcsb.org/structure/7EVY) | 4 | 5 |
| P13487,P15387,P62483 | 3 | [4JTA](https://www.rcsb.org/structure/4JTA) | 8 | 9 |
| Q6J5N4 | 3 | [5KBN](https://www.rcsb.org/structure/5KBN) | 1 | 2 |
| Q86V24 | 3 | [5LX9](https://www.rcsb.org/structure/5LX9) | 1 | 2 |
| P42866,P59768,P62873,P63096 | 3 | [6DDE](https://www.rcsb.org/structure/6DDE) | 5 | 6 |
| Q6IYF9 | 3 | [6IBB](https://www.rcsb.org/structure/6IBB) | 1 | 2 |
| P32245,P59768,P62873,P63092 | 3 | [7AUE](https://www.rcsb.org/structure/7AUE) | 5 | 6 |
| P21453,P59768,P62873,P63096 | 3 | [7EO2](https://www.rcsb.org/structure/7EO2) | 4 | 5 |
| P59768,P62873,P63096,Q99500 | 3 | [7EW2](https://www.rcsb.org/structure/7EW2) | 4 | 5 |
| P08173,P59768,P62873,P63096 | 3 | [7V68](https://www.rcsb.org/structure/7V68) | 4 | 5 |
| P04191 | 2 | [1IWO](https://www.rcsb.org/structure/1IWO) | 1 | 2 |
| P31356 | 2 | [2Z73](https://www.rcsb.org/structure/2Z73) | 1 | 2 |
| B3Y963 | 2 | [3AYF](https://www.rcsb.org/structure/3AYF) | 1 | 2 |
| M1VAN7 | 2 | [3WME](https://www.rcsb.org/structure/3WME) | 1 | 2 |
| N0DKS8 | 2 | [3X3B](https://www.rcsb.org/structure/3X3B) | 1 | 2 |
| P63235 | 2 | [4DJI](https://www.rcsb.org/structure/4DJI) | 1 | 2 |
| P21447 | 2 | [4KSD](https://www.rcsb.org/structure/4KSD) | 1 | 2 |
| P04191,P61012 | 2 | [4KYT](https://www.rcsb.org/structure/4KYT) | 2 | 3 |
| P00720,P20068 | 2 | [4XEE](https://www.rcsb.org/structure/4XEE) | 1 | 2 |
| Q9HVM5 | 2 | [5DIR](https://www.rcsb.org/structure/5DIR) | 1 | 2 |
| Q53TN4 | 2 | [5ZLE](https://www.rcsb.org/structure/5ZLE) | 1 | 2 |
| P33767,P39007,P41543,P46964,P48439,Q02795,Q92316,Q99380 | 2 | [6C26](https://www.rcsb.org/structure/6C26) | 7 | 8 |
| P34972,P59768,P62873,P63096 | 2 | [6KPF](https://www.rcsb.org/structure/6KPF) | 4 | 5 |
| P21554,P59768,P62873,P63096 | 2 | [6KPG](https://www.rcsb.org/structure/6KPG) | 4 | 5 |
| P10145,P25025,P59768,P62873,P63096 | 2 | [6LFM](https://www.rcsb.org/structure/6LFM) | 6 | 7 |
| ... | 132 more | | | |

## too large (51)

| Protein (UniProt) | Entries | Example | Simulated | Deposited assembly |
|---|---|---|---|---|
| P0A386,P0A431,P0A444,P59087,Q8CM25,Q8DHA7,Q8DHJ2,Q8DIF8,Q8DIN8,Q8DIN9,Q8DIP0,Q8DIQ0,Q8DIQ1,Q8DJ43,Q8DJI1,Q8DJZ6,Q9F1K9,Q9F1L5,Q9F1R6 | 5 | [4IXQ](https://www.rcsb.org/structure/4IXQ) | 38 | 40 |
| P0A401,P0A403,P0A405,P0A407,P0A415,P0A420,P0A423,P0A425,P0A427,P0A429,Q8DGB4,Q8DKP6 | 4 | [1JB0](https://www.rcsb.org/structure/1JB0) | 12 | 36 |
| C6TEX2,P05310,P05311,P10793,P12353,P12355,P12357,P17227,P17230,P22179,P36886,Q01667,Q41038,Q41385,Q84U30,Q9S831,Q9SQL2 | 3 | [2WSC](https://www.rcsb.org/structure/2WSC) | 17 | 18 |
| P00125,P00126,P00129,P00130,P13271,P13272,P18946,P23004,P31800 | 2 | [1BCC](https://www.rcsb.org/structure/1BCC) | 18 | 20 |
| A0A1L1QK34,C0HK51,C0HK52,C0HK53,C0HK56,C0HK57,C0HK58,C0HK59,C0HK60,P01096 | 2 | [5LQX](https://www.rcsb.org/structure/5LQX) | 24 | 30 |
| A0A287B4I0,A0A4X1TQQ5,A0A8D0MI69,Q35914,Q35915,Q4VT52,Q95339 | 2 | [6J54](https://www.rcsb.org/structure/6J54) | 14 | 18 |
| P35089,P35094 | 1 | [1IJD](https://www.rcsb.org/structure/1IJD) | 6 | 18 |
| P0A387,P51765,Q8CM25,Q8DIF8,Q8DIN9,Q8DIP0,Q8DIQ1,Q9F1K9 | 1 | [1IZL](https://www.rcsb.org/structure/1IZL) | 16 | 28 |
| P26789,P26790 | 1 | [1NKZ](https://www.rcsb.org/structure/1NKZ) | 18 | 36 |
| P0C1D4,P23230,P23577,P49728,P50369,Q00471,Q08362,Q42496 | 1 | [1Q90](https://www.rcsb.org/structure/1Q90) | 18 | 36 |
| P00829,P05631,P0A6E6,P19483,P68699 | 1 | [1QO1](https://www.rcsb.org/structure/1QO1) | 14 | 18 |
| P12333 | 1 | [1RWT](https://www.rcsb.org/structure/1RWT) | 1 | 60 |
| P0A386,P0A431,P0A444,P59087,Q8CM25,Q8DHA7,Q8DHJ2,Q8DIF8,Q8DIN8,Q8DIN9,Q8DIP0,Q8DIQ0,Q8DIQ1,Q8DJ43,Q8DJZ6,Q9F1K9,Q9F1L5,Q9F1R6 | 1 | [1S5L](https://www.rcsb.org/structure/1S5L) | 18 | 19 |
| P0A386,P0A431,P0A444,P59087,Q8CM25,Q8DHA7,Q8DHJ2,Q8DIF8,Q8DIN8,Q8DIN9,Q8DIP0,Q8DIQ0,Q8DIQ1,Q8DJ43,Q8DJZ6,Q9F1K9,Q9F1L5 | 1 | [2AXT](https://www.rcsb.org/structure/2AXT) | 34 | 36 |
| P69539 | 1 | [2C0X](https://www.rcsb.org/structure/2C0X) | 1 | 51 |
| P05310,P05311,P10793,P12353,P12355,P12357,P17227,P17230,P22179,Q01667,Q41038,Q41385,Q84U30,Q9S831,Q9SQL2,Q9SY97 | 1 | [2O01](https://www.rcsb.org/structure/2O01) | 16 | 17 |
| P00396,P00415,P00423,P00426,P00428,P00429,P00430,P04038,P07470,P07471,P10175,P13183,P68530 | 1 | [2OCC](https://www.rcsb.org/structure/2OCC) | 13 | 26 |
| P04456,P04650,P05740,P05743,P0C2H8,P0CX82,P0CX84,P35179,P38353,P49626,P52871 | 1 | [2WW9](https://www.rcsb.org/structure/2WW9) | 11 | 15 |
| P04456,P04650,P05740,P05743,P0C2H8,P0CX84,P38377,P49626,P60058,P60467 | 1 | [2WWB](https://www.rcsb.org/structure/2WWB) | 11 | 15 |
| P03621 | 1 | [2XKM](https://www.rcsb.org/structure/2XKM) | 1 | 35 |
| D0VWR1,D0VWR2,D0VWR3,D0VWR4,D0VWR5,D0VWR7,D0VWR8,P0A387,P12238,P12239,P12240,P12241,P12312,P12313,P19052,P19054,P51765,P56152,Q7DGD4 | 1 | [3A0B](https://www.rcsb.org/structure/3A0B) | 38 | 40 |
| Q50541,Q9KX50,Q9KX51 | 1 | [3CHX](https://www.rcsb.org/structure/3CHX) | 9 | 15 |
| P00044,P00127,P00128,P00163,P07143,P07256,P07257,P08067,P08525,P22289 | 1 | [3CX5](https://www.rcsb.org/structure/3CX5) | 18 | 19 |
| P00045,P00127,P00128,P00163,P07143,P07256,P07257,P08067,P08525,P22289 | 1 | [3CXH](https://www.rcsb.org/structure/3CXH) | 18 | 19 |
| P0A7L0,P0A7M6,P0ADZ0,P0AG96,P0AG99,P0AGA2,P60624 | 1 | [3J46](https://www.rcsb.org/structure/3J46) | 8 | 14 |
| E1C9K6,E1C9K7,E1C9K8,E1C9K9,E1C9L0,E1C9L1,E1C9L2,E1C9L3,P05310,P05311,P10793,P12355,P17227,P20120,Q32904,Q41038,Q9SQL2 | 1 | [3LW5](https://www.rcsb.org/structure/3LW5) | 17 | 18 |
| P00127,P00128,P00163,P01647,P07143,P07256,P07257,P08067,P08525,P22289,Q53VQ5 | 1 | [4PD4](https://www.rcsb.org/structure/4PD4) | 18 | 22 |
| A1B602,A1B618,A1B619,A1B8N7,A1B8N8,A1B8N9,A1B8P0,A1B8P1 | 1 | [5DN6](https://www.rcsb.org/structure/5DN6) | 23 | 29 |
| Q37695,Q6C326,Q6C338,Q6C877,Q6CFT7 | 1 | [5FL7](https://www.rcsb.org/structure/5FL7) | 18 | 19 |
| P27284,Q4QXJ7 | 1 | [6MX4](https://www.rcsb.org/structure/6MX4) | 12 | 720 |
| P00125,P00126,P00129,P00130,P00157,P07552,P13271,P13272,P23004,P31800 | 1 | [6NHG](https://www.rcsb.org/structure/6NHG) | 11 | 22 |
| Q5XXP3 | 1 | [6NK5](https://www.rcsb.org/structure/6NK5) | 12 | 720 |
| Q5XXP3,Q9DBV4 | 1 | [6NK6](https://www.rcsb.org/structure/6NK6) | 12 | 960 |
| D2KBQ2,Q88628,Q9DBV4 | 1 | [6NK7](https://www.rcsb.org/structure/6NK7) | 16 | 1020 |
| P63386,P64602,P64604,P64606 | 1 | [6XBD](https://www.rcsb.org/structure/6XBD) | 12 | 14 |
| O05000,P29388,P60497,P92533,P92558,P93313,Q04614,Q84W12,Q8LGE7,Q8RWA7,Q94AL6,Q9C6B3,Q9C9Z5,Q9FWR5,Q9FYF8,Q9LZI6,Q9SMN1,Q9SRR8,Q9ZPY5,Q9ZUX4 | 1 | [7AQQ](https://www.rcsb.org/structure/7AQQ) | 20 | 21 |
| Q79VD7,Q79VE8,Q79VE9,Q8NMB4,Q8NNK2,Q8NNK3,Q8NNK5,Q8NP09,Q8NS61,Q8NSJ8,Q9AEL8 | 1 | [7Q21](https://www.rcsb.org/structure/7Q21) | 23 | 26 |
| A8DJF8,G2LDR3,G2LDR4,G2LDR8,G2LEN5,G2LHG2,G2LJ20,G2LK98 | 1 | [7VZG](https://www.rcsb.org/structure/7VZG) | 12 | 14 |
| A0ACD6B989,P0A410,P58560,P58564,P58565,P58566,P58568,P58573,P58575,P58576,Q8YNB0,Q8YQ35 | 1 | [7Y3F](https://www.rcsb.org/structure/7Y3F) | 13 | 17 |

## judgement (157)

| Protein (UniProt) | Entries | Example | Simulated | Deposited assembly |
|---|---|---|---|---|
| P02945 | 47 | [1JV6](https://www.rcsb.org/structure/1JV6) | 1 | 1 |
| P43005 | 9 | [6X2Z](https://www.rcsb.org/structure/6X2Z) | 1 | 1 |
| P37019 | 7 | [3NMO](https://www.rcsb.org/structure/3NMO) | 1 | 1 |
| O59010 | 7 | [6UWF](https://www.rcsb.org/structure/6UWF) | 1 | 1 |
| P08195,Q01650 | 6 | [8KDF](https://www.rcsb.org/structure/8KDF) | 2 | 2 |
| P00125,P00126,P00129,P00130,P00157,P07552,P13271,P13272,P23004,P31800 | 4 | [1BE3](https://www.rcsb.org/structure/1BE3) | 11 | 11 |
| P29033 | 4 | [3IZ1](https://www.rcsb.org/structure/3IZ1) | 6 | 6 |
| P38054,P77239 | 3 | [3T51](https://www.rcsb.org/structure/3T51) | 3 | 3 |
| Q13635,Q15465 | 3 | [6DMY](https://www.rcsb.org/structure/6DMY) | 3 | 2 |
| P17302 | 3 | [7XQG](https://www.rcsb.org/structure/7XQG) | 6 | 6 |
| P0A334 | 2 | [1JQ1](https://www.rcsb.org/structure/1JQ1) | 4 | 4 |
| P29972 | 2 | [1H6I](https://www.rcsb.org/structure/1H6I) | 1 | 1 |
| P31224 | 2 | [9FDP](https://www.rcsb.org/structure/9FDP) | 1 | 1 |
| P0A386,P0A431,P0A444,P59087,Q8CM25,Q8DHA7,Q8DHJ2,Q8DIF8,Q8DIN8,Q8DIN9,Q8DIP0,Q8DIQ0,Q8DIQ1,Q8DJ43,Q8DJI1,Q8DJZ6,Q9F1K9,Q9F1L5,Q9F1R6 | 2 | [3KZI](https://www.rcsb.org/structure/3KZI) | 19 | 19 |
| P42260 | 2 | [9C5Z](https://www.rcsb.org/structure/9C5Z) | 4 | 4 |
| Q9R186 | 2 | [5WO6](https://www.rcsb.org/structure/5WO6) | 1 | 1 |
| P43003 | 2 | [5LLM](https://www.rcsb.org/structure/5LLM) | 1 | 1 |
| Q15758 | 2 | [8QRQ](https://www.rcsb.org/structure/8QRQ) | 1 | 1 |
| Q7L0J3 | 2 | [9OKF](https://www.rcsb.org/structure/9OKF) | 1 | 1 |
| A0A1H1XA63 | 2 | [8QLE](https://www.rcsb.org/structure/8QLE) | 1 | 1 |
| Q94A76 | 2 | [9J0Y](https://www.rcsb.org/structure/9J0Y) | 4 | 4 |
| P46093 | 2 | [8Z66](https://www.rcsb.org/structure/8Z66) | 1 | 1 |
| P35372 | 1 | [9MQH](https://www.rcsb.org/structure/9MQH) | 1 | 1 |
| P42212 | 1 | [6WVD](https://www.rcsb.org/structure/6WVD) | 1 | 1 |
| P02724 | 1 | [5EH6](https://www.rcsb.org/structure/5EH6) | 1 | 1 |
| P42196,P42259 | 1 | [7ZCM](https://www.rcsb.org/structure/7ZCM) | 2 | 2 |
| P07038 | 1 | [7NXF](https://www.rcsb.org/structure/7NXF) | 1 | 1 |
| P0DOF5 | 1 | [1MP6](https://www.rcsb.org/structure/1MP6) | 1 | 1 |
| P23415 | 1 | [2M6B](https://www.rcsb.org/structure/2M6B) | 1 | 1 |
| A0ACD6B968 | 1 | [9MEM](https://www.rcsb.org/structure/9MEM) | 1 | 1 |
| P17787 | 1 | [2K58](https://www.rcsb.org/structure/2K58) | 1 | 1 |
| Q8TD43 | 1 | [9I3R](https://www.rcsb.org/structure/9I3R) | 4 | 4 |
| A0ABF7PH53 | 1 | [6T6V](https://www.rcsb.org/structure/6T6V) | 1 | 1 |
| O35433 | 1 | [8T0Y](https://www.rcsb.org/structure/8T0Y) | 4 | 4 |
| P0A386,P0A431,P0A444,P59087,Q8CM25,Q8DHA7,Q8DHJ2,Q8DIF8,Q8DIN8,Q8DIN9,Q8DIP0,Q8DIQ0,Q8DIQ1,Q8DJ43,Q8DJI1,Q8DJZ6,Q8DKM3,Q9F1K9,Q9F1L5,Q9F1R6 | 1 | [5MX2](https://www.rcsb.org/structure/5MX2) | 20 | 20 |
| A0A1L8F5J9,A7XY94 | 1 | [5UN1](https://www.rcsb.org/structure/5UN1) | 6 | 4 |
| Q9H3H5 | 1 | [5LEV](https://www.rcsb.org/structure/5LEV) | 1 | 1 |
| Q8A6W3,Q8A6W4 | 1 | [5T3R](https://www.rcsb.org/structure/5T3R) | 2 | 2 |
| Q5M4V4 | 1 | [6BUI](https://www.rcsb.org/structure/6BUI) | 1 | 1 |
| P0ABE7,P30556 | 1 | [6DO1](https://www.rcsb.org/structure/6DO1) | 3 | 2 |
| ... | 22 more | | | |

Every entry, with its counts, is in the TSV beside this file.
