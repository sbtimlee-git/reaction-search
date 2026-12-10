# Reaction Condition & Result Search — ChemSketch Integrated

`sbtimlee-git/chemsketch` 2D 화학 구조 편집기와 공개 반응 데이터베이스(ORD / USPTO 10,000+건)를 연동해, Starting Material과 Product로 반응 조건(촉매, 시약, 용매, 온도, 시간, 분위기)과 결과(수율, 출처, 실험 절차)를 검색하는 웹 앱입니다.

## 주요 기능
- **ChemSketch 2D 구조 편집기 임베드 연동** (`static/chemsketch/`, `static/index.html`)
  - `embedBridge.ts` 양방향 `postMessage` 프로토콜(`chemsketch:ready`, `chemsketch:change`, `chemsketch:export`, `chemsketch:load`) 연동
  - 캔버스에서 그린 구조를 원클릭으로 Starting Material / Product 트레이에 추가하고, 트레이의 분자 카드를 다시 ChemSketch로 불러와 편집 가능
  - 한 캔버스에 여러 출발물질을 함께 그린 경우 자동 분리(`_split_multi_organic_fragments`), 무기염/카운터이온은 자동 제거
- **다중 입력 포맷 지원 (`app/chemistry.py`)**: `ChemSketch ExportPayload`, `SMILES`, `Molfile V2000/V3000`, `SDF`, `MoleculeGraph JSON`
- **3단계 계층 검색 + 인메모리 캐시 (`app/search_engine.py`)**:
  1. `Exact Match` (`InChIKey` / `InChIKey-14`)
  2. `Substructure Match` (RDKit `HasSubstructMatch`, 고유 분자 중복 제거)
  3. `Similarity Search` (Morgan FP `ECFP4`, C++ `BulkTanimotoSimilarity`)
- **조건별 그룹화 요약 (`group_hits_by_condition`)**:
  - 촉매 + 용매 조합별 보고 건수, 최고/평균 수율, 평균 온도/시간 요약 및 개별 반응 펼치기
  - ORD 원시 SMILES 용매/촉매/리간드를 표준 명칭(`Toluene`, `1,4-Dioxane`, `Pd(OAc)2`, `BINAP` 등)으로 자동 정규화

## 빠른 시작

```bash
# 1. 샘플 문헌 데이터 시딩 (18건)
python3 -m etl.seed_sample

# 2. 공개 ORD/USPTO 6종 데이터셋 일괄 적재 (~10,230건)
python3 -m etl.ord_loader --preset all

# 3. 서버 실행
uvicorn app.main:app --host 0.0.0.0 --port 8000 --reload
```

## ChemSketch 빌드 갱신 방법

```bash
cd /home/antigravity/sbtimlee-git/chemsketch
npm ci && npm run build
rm -rf /home/antigravity/reaction-search/static/chemsketch
cp -r dist /home/antigravity/reaction-search/static/chemsketch
```
