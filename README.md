# Reaction Condition & Result Search — ChemSketch Integrated

[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/sbtimlee-git/reaction-search?quickstart=1)

`sbtimlee-git/chemsketch` 2D 화학 구조 편집기와 공개 반응 데이터베이스(ORD / USPTO 10,000+건) 및 실시간 Europe PMC 문헌 보완 검색을 연동해, Starting Material과 Product로 반응 조건(촉매, 시약, 용매, 온도, 시간, 분위기)과 결과(수율, 출처, 실험 절차)를 검색하는 웹 앱입니다.

## 주요 기능
- **ChemSketch 2D 구조 편집기 임베드 연동** (`static/chemsketch/`, `static/index.html`)
  - 양방향 `postMessage` 브릿지(`chemsketch:ready`, `chemsketch:change`, `chemsketch:export`, `chemsketch:load`)
  - **단일 캔버스 반응 화살표(`→`) 자동 분리** (`POST /api/v1/parse-reaction-canvas`): 화살표 꼬리(SM)와 머리(Product)를 자동 분리해 원클릭 검색
  - 한 캔버스 다중 유기 반응물 자동 분리 및 무기염/카운터이온 자동 제거
- **4단계 계층 검색 + 인메모리 캐시 (`app/search_engine.py`, `app/reaction_classifier.py`)**:
  1. `Exact Match` (`InChIKey` / `InChIKey-14`)
  2. `Substructure Match` (RDKit `HasSubstructMatch`)
  3. `Reaction Core Match` (SMARTS 기반 12대 유기합성 변환 분류 + RDKit `CreateDifferenceFingerprintForReaction`)
  4. `Similarity Search` (Morgan FP `ECFP4`, C++ `BulkTanimotoSimilarity`)
- **조건별 그룹화 요약 & 내보내기**:
  - 촉매 + 용매 조합별 보고 건수, 최고/평균 수율, 평균 온도/시간 요약 + ORD 원시 SMILES 명칭 정규화
  - Excel/ELN 호환 **CSV(UTF-8 BOM)** 및 **JSON** 다운로드
- **실시간 문헌 보완 검색 (`app/literature_fallback.py`)**:
  - PubChem PUG REST + Europe PMC REST API로 관련 논문 초록과 조건 힌트(수율·온도·시간·촉매·용매) 추출 (`POST /api/v1/literature-search`)

## 빠른 시작 (Docker 추천)

```bash
# 1. 웹 앱 실행 (최초 구동 시 샘플 + 공개 ORD ~1만 건 자동 적재)
docker compose up --build

# (선택) 대용량 PostgreSQL 16 서비스까지 함께 구동
docker compose --profile postgres up -d
```

## 로컬 Python 실행

```bash
pip install -r requirements.txt

# 1. 샘플 문헌 데이터 시딩 (18건)
python3 -m etl.seed_sample

# 2. 공개 ORD/USPTO 6종 데이터셋 일괄 적재 (~10,230건)
python3 -m etl.ord_loader --preset all

# (선택) 추가 ORD/USPTO 데이터셋 자동 탐색 배치 적재 (예: 10개 샤드 x 2,000건)
python3 -m etl.ord_loader --discover 10 --limit 2000

# 3. 서버 실행
uvicorn app.main:app --host 0.0.0.0 --port 8000 --reload
```

## 대용량 PostgreSQL 마이그레이션

```bash
pip install "psycopg[binary]>=3.2"
DATABASE_URL=postgresql://reactions:reactions@localhost:5432/reactions \
  python3 -m etl.migrate_to_postgres --sqlite data/reactions.db
```
