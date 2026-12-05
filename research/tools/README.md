# researchctl — мінімальна навігація й контроль цілісності (#18)

Python 3.9+ (standard library), Git з повною історією; команди з кореня репозиторію:

```sh
python research/tools/researchctl.py status
python research/tools/researchctl.py status MAG
python research/tools/researchctl.py next CODE
python research/tools/researchctl.py index MET
python research/tools/researchctl.py dependencies MAG
python research/tools/researchctl.py validate
python -m unittest discover -s research/tools -v
```

Команди лише читають; не змінюють STATE, Issues, файли чи Git refs. validate повертає JSON і код 1 за помилок. Перевіряє локальні ID та Next ID, поля/розділи STATE, прості Markdown-посилання в нових напрямах і тематичних покажчиках, точні Git-посилання (full clone), покриття старого зрізу, маніфести file/files (рядок, об'єкт, список або словник шляхів), розміри та SHA-256 локальних байтів, Git blob SHA за наявності, base64/zlib і декодовані контрольні суми. Не запускає наукові скрипти, не підтверджує математичні твердження, не читає зовнішні Library дані, не перевіряє всі історичні Markdown-посилання чи вкладені extension метадані. Зовнішні дані й історичні розширення — явні warnings, не підтверджене відновлення. Під час #19 перевірити фактичне завантаження MAG і відтворення CODE окремо.

Десять unit tests виконано в локальній ізольованій копії: правильний стан, відсутній історичний файл, помилковий next ID, дублікат ID, бите посилання, пошкоджена контрольна сума, помилкова декодована контрольна сума, зовнішній файл, схеми маніфестів, вихід за межі репозиторію. Повний Git checkout в поточному контейнері недоступний (DNS github.com); запуск на реальному архіві окремо підтвердити, а не підміняти тестом на fixture.
