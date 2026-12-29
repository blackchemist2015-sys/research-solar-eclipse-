# Solar corona, total solar eclipse of 2 August 2027

Supporting calculations for the IAU paper on a network of ground-based telescopes: Bahariya and Luxor (confirmed), with tentative stations in Tunisia and Saudi Arabia (Sfax and Jeddah are example positions).

`circumstances/` computes contact times, totality duration and Sun position for each proposed site (UTC; Egypt is UTC+3 on eclipse day).

```bash
pip install -r circumstances/requirements.txt
python circumstances/local_circumstances.py > circumstances/sites.csv
```
