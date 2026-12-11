# Etapa 59 — Certificado dual de massa para o contramodelo de dois setores

11/12/2026. Base 8c2a80b08d76f5a9250e33ec3456cda9b277db61, Etapas 57 e 58 relidas diretamente no HEAD e no commit anterior. Resultado incondicional para uma classe restrita de contramodelos; não é uma cota pontual para todo E_Q. Sem reivindicação de prioridade.

## 1. Resultado

Escreva X=N², t em (X,4X), n=floor(sqrt(t)), v=(t-n²)/(2n+1), W=w(v), onde w é qualquer kernel fixo, periódico contínuo, não negativo e de integral 1 (inclui w=1 e 30v²(1-v)²). Exclua quadrados perfeitos. Use A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²) e A0(t)=sum_{d|t,d²<t} lambda(d). Denote C=sum_{primos} W(t).

Considere pesos artificiais b(t) em [0,2], iguais a zero nos primos e a 1 exceto em primos, semiprimos distintos pq com p<q e p>n^(1/4), e triplos distintos p<q<r<pq (podem ter qualquer fator mínimo). Os pesos podem depender arbitrariamente de t e N, inclusive da fase ou da janela. Defina Delta F=sum W(t)(b(t)-1)F(t). Afirmamos:

    Delta(A/log X) - (3/10) Delta(1) - (3/20) Delta(A0)
      <= -(g+o(1)) C,
    g = 11/20 - D > 3/1000,
    D = (3/10) log(9/25) + (17/10) log(289/175)
      = 0.54629383986... .
    
Em particular, se Delta A=o(X), Delta A0=o(X/log X), então

    liminf Delta(1)/C >= (10/3)g = 0.0123538671... .

Portanto o modelo da Etapa 58 com c=1/4 NÃO pode ser ampliado dentro desses dois setores e pesos [0,2] para preservar também a massa total com erro o(X/log X). A conclusão inclui pesos dependentes de cada janela, e não exige que as perturbações dos semiprimos ou dos triplos tenham sinal fixo. Vale também para fronteiras de rugosidade de semiprimos c>=1/4 (a capacidade só diminui). Não se estende automaticamente a c pequeno.

## 2. Certificado pontual e sinais

Defina a função dual

    F_X(t)=A(t)/log X - (3/10)(1+A0(t)/2).

Nos primos A=log t e A0=1, logo F_X=log(t)/log X-9/20 >=11/20.
Nos semiprimos pq distintos A=2log p e A0=0; portanto F_X=2log p/log X-3/10.
Nos triplos equilibrados A=0 e A0=-2, logo F_X=0. Essas identidades seguem enumerando divisores pequenos: 1,p para pq, e 1,p,q,r para pqr equilibrado, com sinais +,-,-,- no último caso. Não se modifica inteiro com quadrado próprio, preservando essa contribuição exatamente.

Para qualquer subconjunto J de (X,4X), e pesos W>=0, sem hipótese de distribuição,
    
    sum_{t in J} W(t)(b(t)-1)F_X(t)
       <= -sum_{primos in J} W(t) F_X(t)
          +sum_{semiprimos admissíveis in J} W(t)|F_X(t)|.

Isso é uma cota pontual FINITA para a perturbação artificial, válida inclusive para J uma janela, e não uma cota sobre o resíduo físico. A segunda soma é a capacidade exata de maximização do lado esquerdo, pois b-1 pertence a [-1,1] e pode escolher seu sinal independentemente em cada semiprimo. Os triplos são anulados, mesmo se sua massa crescer.

## 3. Avaliação da capacidade, sem RH

Para a=1/8 e u=log p/log X, a medida limite dos semiprimos, dividida por 3X/log X, tem densidade du/[u(1-u)] em [a,1/2]. Prova: congele p>X^a e p<sqrt X; o TNP dá uniformemente #q em (X/p,4X/p) = (3+o(1))X/[p(1-u)log X]. O corte p>n^(1/4) difere na faixa X^a<p<4^a X^a, de massa o(X/log X) por TNP e soma parcial; a faixa sqrt X<=p<2sqrt X contribui O(X/log² X). As medidas de reciprocidade de primos convergem para du/u em [a,1/2], novamente por TNP e somação parcial. Para qualquer função contínua limitada f(u), segue a integral indicada.

A mesma medida vale com W=w(v). De fato, o lema bilinear da Etapa 58, seção 2, é uniforme para coeficientes limitados, e pode absorver f(log p/log X) no fator pequeno. Para cada frequência fixa k!=0, os blocos com p>=X^a, q>=sqrt X dão economia de potência O_k(X^(1-min(a,1/4)/2)) por bloco, com O(log² X) blocos; isso é o(X/log X). A diferença v-{sqrt t} é <=1/(4H). Aproximação trigonométrica uniforme de w e a estimativa de modo zero acima provam a transferência. O denominador C~3X/log X segue da equidistribuição de {sqrt p} de Tolev. Não há uniformidade em w que varie com N. Para w=1 não se necessita de Tolev nem do lema bilinear.

Tome f(u)=|2u-3/10|. A integral é

    D = integral_{1/8}^{1/2} |2u-3/10| du/[u(1-u)].

Quebrando em s=3/20, as primitivas de (2u-k)/(u(1-u)) são -k log u -(2-k) log(1-u), com k=3/10. Logo D=k log(s²/(a/2))+(2-k) log((1-s)²/((1-a)/2)), que dá a expressão na seção 1. A desigualdade estrita pode ser certificada sem ponto flutuante. Para r>1, y=(r-1)/(r+1), log r=2 sum_{j>=0} y^(2j+1)/(2j+1); truncando após j=9, a cauda é <=2 y^21/[21(1-y²)]. Aplicando com r=25/9,289/175 dá log(25/9)>1.0216 e log(289/175)<0.5017 (comparações racionais exatas no script). Daí D<0.3*(-1.0216)+1.7*0.5017=0.54641<0.547. O gap g>0.003 está provado. O valor decimal do gap é apenas aproximação.

Como sum_{primos} W F_X=(11/20+o(1)) C, a desigualdade da seção 2 dá a afirmação. Se os dois momentos centrados são preservados assintoticamente, o termo -0.3 Delta(1) tem de responder pelo gap. Mais geralmente, se permitir modificações em outros setores, elas devem fornecer contribuição dual positiva de pelo menos (g+o(1))C para preservar os três momentos. A inclusão de outros setores pode ser muito fácil: a presente prova não demonstra o contrário.

## 4. Testes realizados

O corpo de run do script mass_dual_capacity_test.js foi executado duas vezes em V8. BigInt para as duas séries logarítmicas com controle racional de cauda, para o sinal dos coeficientes semiprimos (p^20 versus X^3, com tolerância de ponto flutuante apenas na comparação com log), e coeficientes inteiros exatos para os triplos. As 108 verificações duais sintéticas incluem repetições entre os quatro blocos. As contagens de setores são inteiras; pesos suaves, logaritmos reais e classificação por sinal do gap local são em ponto flutuante, não certificações intervalares. Corte p^4>n exato nessa escala. Foram 1920 janelas.

Resultado efetivamente retornado:

```json
{
  "logUpperApprox": 0.5462938398615662,
  "checks": 108,
  "triples": 117914,
  "semis": 503260,
  "out": [
    {
      "N": 128,
      "uniformGap": 0.08666040442385572,
      "smoothGap": 0.08267130410010616,
      "windowsPositive": 90,
      "windows": 128
    },
    {
      "N": 256,
      "uniformGap": 0.06775288160728565,
      "smoothGap": 0.07299974302742318,
      "windowsPositive": 199,
      "windows": 256
    },
    {
      "N": 512,
      "uniformGap": 0.0529267704942691,
      "smoothGap": 0.05372819683912564,
      "windowsPositive": 377,
      "windows": 512
    },
    {
      "N": 1024,
      "uniformGap": 0.03963705259707565,
      "smoothGap": 0.040933610813688334,
      "windowsPositive": 773,
      "windows": 1024
    }
  ]
}
```

A aproximação numérica do gap agregado é ainda muito superior ao limite assintótico: convergência lenta. Os números de janelas com certificado positivo não provam positividade em todas; mesmo uma janela com certificado positivo não implica Legendre, pois a desigualdade usa a massa real dos primos.

## 5. Fontes e limites

D. I. Tolev, On the joint distribution of the fractional parts of different prime powers, Russian Math. Surveys 44:6 (1989), 192–193, DOI 10.1070/RM1989V044N06ABEH002296, texto original consultado em https://www.mathnet.ru/links/1e8408f72e7dfa4127bc4f681755c2d4/rm1951_eng.pdf . A tentativa de inspeção visual redirecionou ao portal. Andrew Granville, Sieving intervals and Siegel zeros, DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf , texto e imagem conferidos, contexto clássico da barreira de paridade; não atribuímos o certificado dual a esse trabalho.

Decisão: acrescentar a conservação da massa, que é uma informação distinta dos dois momentos, antes de investigar correlações bilineares mais caras. O contramodelo específico da Etapa 58 não é revogado para seus dois momentos originais. A nova separação só vale para suporte restrito e c>=1/4, com os quadrados intocados. Pode falhar para c menor, pesos fora de [0,2] ou perturbações em outros setores (inclusive triplos desequilibrados). Próximo alvo: medir e restringir a capacidade dual desses outros setores sob conservação adicional de marginais de divisores, em vez de supor que o gap sozinho resolva a paridade. Não há cota pontual decisiva para E_Q físico, revisão independente, prova de originalidade ou certificação Lean. Legendre e RH em aberto.
