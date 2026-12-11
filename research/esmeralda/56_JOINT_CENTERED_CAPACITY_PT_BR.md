# Etapa 56 — Capacidade conjunta dos dois momentos centrados

11/12/2026. Base 0f15babd55c4ee96d36b8e0cfd174a65dcc6af17. Lidas as etapas 54–55 pelo diff. A sugestão de recuperar A0 na Etapa 55 é testada contra uma classe estritamente maior de contramodelos. O resultado é finito, incondicional e independente das estimativas assintóticas das etapas anteriores.

## 1. Critério necessário e suficiente

Mesma janela, kernel W>=0, corte 1<=z<n², A(t)=sum_{d|t,d²<t} lambda(d)log(t/d²), A0(t)=sum_{d|t,d²<t} lambda(d). Considere pesos b(t) que zeram os primos da janela, ficam em [0,B] (B>=1) nos compostos livres de quadrados com P^-(t)>z, e são 1 nos demais. Todos os primos da janela estão na fibra de valorações zero. Defina S=sum_p W(p)log p, C=sum_p W(p). Nos compostos livres de quadrados rugosos de paridade par defina P=sum W max(A,0), M=sum W max(-A,0); nos de paridade ímpar defina J=sum W max(A0,0), K=sum W max(-A0,0).

Existe um tal peso preservando exatamente AMBAS as somas de A e A0, inclusive multiplicadas por qualquer função g das valorações nos primos <=z, se e somente se

    S <= (B-1)P + M,
    C <= (B-1)J + K.

Prova: para t livre de quadrados composto, complementação dos divisores d e t/d dá A0=0 se lambda(t)=+1, porque a soma total é zero; quando lambda(t)=-1, a soma centrada completa é 2A, mas a soma completa é zero para composto livre de quadrados: sum lambda(d)=0 e sum lambda(d)log d=0 (expandir por primos, há outro fator 1-1). Nos primos A=log p e A0=1. Portanto os compostos que podem repor S e os que podem repor C são disjuntos; não há custo cruzado. A capacidade máxima de reposição de cada momento é obtida elevando os pesos dos coeficientes positivos a B e reduzindo os negativos a 0. Cada valor entre 0 e essa capacidade é atingido interpolando linearmente entre esse extremo e os pesos 1. Se a capacidade é zero, só a massa retirada zero pode ser reposta, e se usa peso 1. Isto prova necessidade e suficiência, inclusive os casos degenerados. Todas as mudanças estão na mesma fibra rugosa, logo a identidade para g segue por multiplicação por g(0). A correção dos quadrados próprios R(t) não é afetada, pois nenhum inteiro não livre de quadrados foi alterado; não se afirma preservação de uma convolução reponderada.

Para B=2, o critério torna-se

    S <= U=P+M,   C <= V=J+K.

Quando satisfeito, uma construção explícita é b=1+sign(A) S/U nos pares e b=1+sign(A0) C/V nos ímpares compostos (quociente 0 se numerador e denominador zero). O menor desvio máximo |b-1| nos COMPOSTOS é max(S/U,C/V) se esse valor <=1. Necessidade segue da desigualdade triangular, e a fórmula atinge o limite. Não se inclui os primos no cálculo desse desvio, pois eles têm peso 0 por definição. Mais geralmente, para desvio u>=0, respeitando b>=0, a capacidade de cada setor é u vezes a massa positiva mais min(u,1) vezes a negativa. Assim, mesmo permitir B arbitrariamente alto não resolve o setor de contagem quando J=0 e C>K.

Consequência: A0 detecta o modelo específico da etapa 55, mas não necessariamente a classe de pesos ampliada. Por outro lado C>V é um certificado exato de impossibilidade nessa classe com teto 2, mesmo se a condição logarítmica for satisfeita. Nenhuma destas afirmações implica que haja uma janela aritmética sem primos. O critério depende da massa real dos primos, não é um método de encontrá-los.

## 2. Setor dos três fatores

Para t=pqr com p<q<r, A0= -2 se r²<t, e A0=0 se r²>t. Com efeito, se r<pq, os divisores abaixo da raiz são 1,p,q,r; se r>pq, são 1,p,q,pq. Não ocorre igualdade para livre de quadrados. Logo o setor de três fatores só oferece capacidade por DIMINUIÇÃO de pesos. Em particular, se z^4 >= (n+1)², os únicos compostos livres de quadrados rugosos têm dois ou três fatores, e todo produto de três fatores nessa classe tem r²<t (pq>z²>=sqrt(t)). Então J=0 e K=2 sum_{pqr rugosos} W(pqr); a condição C<=K independe do teto superior B. Se z^3 >= (n+1)², não há triplos e A0 conta somente os primos nesse suporte. Esses casos não ampliam a fronteira de crivo disponível: estão muito além dos expoentes pequenos da etapa 48. São uma descrição exata do obstáculo, não estimativas pontuais de C ou K.

## 3. Experimento reproduzível

Executado o corpo de run de joint_centered_capacity_test.js em V8, duas vezes, antes da publicação. Bases n=128,144,...,2048 (121 janelas), seis cortes, kernel inteiro h²(H-h)² proporcional ao W. Aritmética BigInt para massas de A0 e para A com log p substituído pelo peso inteiro aditivo floor(log2(p))+1; corte d²<t sempre exato. A identidade de projeção e a fórmula de três fatores não dependem dessa substituição. Verificações simultâneas de A e A0 com os pesos racionais da fórmula acima. Em paralelo, teste em ponto flutuante com logaritmos verdadeiros e margem relativa 1e-12 no limiar de A, sem certificação intervalar; A0 continua exato. Resultado:

```json
{
  "projections": 160147,
  "verified": 116,
  "rowsChecked": 120238,
  "stats": {
    "2": {
      "cases": 121,
      "cap2": 89,
      "realCap2": 84,
      "countFails": 32,
      "logFails": 2,
      "minCountRatio": 0.6727623229231929,
      "maxCountRatio": 1.5441346274639662
    },
    "5": {
      "cases": 121,
      "cap2": 2,
      "realCap2": 2,
      "countFails": 119,
      "logFails": 29,
      "minCountRatio": 0.9734839220466288,
      "maxCountRatio": 3.5543031998308905
    },
    "11": {
      "cases": 121,
      "cap2": 0,
      "realCap2": 0,
      "countFails": 121,
      "logFails": 61,
      "minCountRatio": 1.3013071144387893,
      "maxCountRatio": null
    },
    "n^.2": {
      "cases": 121,
      "cap2": 25,
      "realCap2": 23,
      "countFails": 96,
      "logFails": 10,
      "minCountRatio": 0.8711450760193108,
      "maxCountRatio": 1.7694160534089776
    },
    "n^.35": {
      "cases": 121,
      "cap2": 0,
      "realCap2": 0,
      "countFails": 121,
      "logFails": 62,
      "minCountRatio": 1.271291576213842,
      "maxCountRatio": 3.5543031998308905
    },
    "n^.55": {
      "cases": 121,
      "cap2": 0,
      "realCap2": 0,
      "countFails": 121,
      "logFails": 120,
      "minCountRatio": 3.400376853895937,
      "maxCountRatio": null
    }
  }
}
```

null no máximo de razão significa Infinity (alguma janela com V=0 e C>0). A tabela mostra que o novo teste elimina o contramodelo com teto 2 em muitas janelas finitas, mas também que ele sobrevive em 84/121 janelas para z=2 (teste de log real aproximado). Para z=n^.2, 23/121; para z=5, 2/121. Para os demais cortes testados, nenhuma. Não são frequências assintóticas, nem a fronteira efetiva da etapa 48 é representada por esses expoentes ilustrativos. Os 116 casos de preservação conjunta exata usam pesos aditivos inteiros, não logaritmos reais; as identidades para logaritmos reais são provadas na seção 1, condicionadas às capacidades.

## 4. Decisão e limites

O ganho é uma caracterização exata, com teste computacional, da classe de contramodelos locais ampliada, e uma limitação forte no setor de três fatores. A sugestão de A0 isolado deve ser acompanhada por informação sobre a capacidade dos compostos ímpares (principalmente os triplos equilibrados) ou por relações que vinculam pesos entre inteiros. Próxima direção: obter informação sobre esses triplos, sem pressupor distribuição pontual de produtos de três primos. Não há nova cota superior decisiva de E_Q, nem controle assintótico das capacidades, nem prova de que toda a classe de pesos é aritmeticamente realizável.

Contexto primário: A. Granville, Sieving intervals and Siegel zeros, DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf (página visualizada nesta rodada), para os exemplos clássicos de paridade. O critério finito é deduzido acima, não atribuído a Granville. Revisão independente, novidade e Lean pendentes. Legendre e RH em aberto. Sem merge, PR, build remoto ou despesas solicitadas. Commit [skip ci].
