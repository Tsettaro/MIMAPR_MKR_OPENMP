# Проверка модульной структуры

Монолитный исходник разделён на независимые модули с плоским каталогом заголовков `include/*.hpp` и реализациями в `src/*.cpp` (без пространств имён).

## Состав модулей

- **Заголовки (`include/`)**: [application.hpp](include/application.hpp), [comparison.hpp](include/comparison.hpp), [config.hpp](include/config.hpp), [geometry.hpp](include/geometry.hpp), [mesh.hpp](include/mesh.hpp), [output.hpp](include/output.hpp), [simulation.hpp](include/simulation.hpp), [solver.hpp](include/solver.hpp), [timing.hpp](include/timing.hpp), [types.hpp](include/types.hpp), [validation.hpp](include/validation.hpp).
- **Реализации (`src/`)**: [main.cpp](src/main.cpp), [application.cpp](src/application.cpp), [comparison.cpp](src/comparison.cpp), [geometry.cpp](src/geometry.cpp), [mesh.cpp](src/mesh.cpp), [output.cpp](src/output.cpp), [simulation.cpp](src/simulation.cpp), [solver.cpp](src/solver.cpp), [timing.cpp](src/timing.cpp), [validation.cpp](src/validation.cpp).

Точка входа [src/main.cpp](src/main.cpp) содержит только вызов `runApplication(argc, argv)`. Таймер общего времени `programStart` запускается при входе в `runApplication`.

## Проверка сборки и зависимостей

- Все 11 заголовков в `include/` и все 10 файлов в `src/` участвуют в сборке.
- Сборка через [Makefile](Makefile) (`lab1_serial` и `lab1_omp` с `-O2 -std=c++17 -Wall -Wextra -Wpedantic`) проходит без предупреждений; зависимости от заголовков отслеживаются автоматически через `-MMD -MP`.
- Сборка через [CMakeLists.txt](CMakeLists.txt) (`cmake -S . -B build`, `cmake --build build`, `ctest --test-dir build`) проходит без предупреждений и успешно выполняет тест `numerical_consistency`.
- Последовательная и OpenMP-самопроверки (`make test`) проходят полностью.
- Для получения серии замеров производительности используйте:
  ```bash
  python3 benchmark.py --threads 2 --repeats 5
  ```
