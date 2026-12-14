# Etapa 138 — Interseção de caudas assinadas e exclusão de potências no erro semiprimo positivo

14/12/2026. HEAD inicial 6f46d9e870b66358bb02ef1f7c438102d333431e (137); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35,133–137. A negatividade integral da 137 não assegura sinal pontual. Aqui obtemos sinal pontual para todos os núcleos quadrados suportados em no máximo dois primos, com expoentes arbitrários; e isolamos os trios livres de quadrados como única contribuição positiva de primeira ordem. Não é cota da massa semiprima total.

## 1. Teorema algébrico de sinal, sem entrada analítica

Mesma notação da 134: A(s)=sum_{d|s,d<sqrt(s)} lambda(d) log(s/d²); t=a²pq, p<q primos, Delta=A(t)-m(a,pq)A(pq), m=prod_{r^h||a,r|pq}(h+1). Suponha gcd(a,pq)=1 e pq>=a²; ponha x=log(q/p). Pela identidade física 133(6)/134(4),

    Delta=D_a(x)=-sum_s c_s (|s|-x)_+,

com c_s da convolução das medidas locais mu_{h,u}=sum_{j=-h}^h (-1)^(h-j) delta_{ju}, u=2log r para r^h||a. Cada medida é simétrica de massa 1. Para a=r^h s^k, r!=s, h,k>=1, temos o resultado EXATO

    Delta=-2 | B_{h,u} intersect (x-B_{k,v}) | <= 0,       (1)

onde |.| é medida de Lebesgue, v=2log s, B_{h,u}=(-infinito,-hu) union a união dos intervalos ((j-1)u,ju), j=h,h-2,...,-h+2. Extremos são irrelevantes. A interseção tem medida finita. O resultado vale para quaisquer u,v>0, x>=0, não depende de propriedades dos logaritmos de primos. A 135 demonstrava apenas a potência pura e o produto de dois primos simples; (1) permite todos os expoentes.

Prova: a cauda T_mu(t)=mu((t,infinito)) de cada medida local, salvo extremos, é exatamente 1_B(t). Isso resulta da alternância 1,-1,1,...,1 lida desde o maior átomo. Para duas medidas assinadas finitas discretas mu,nu,

    sum_{s,t} mu(s)nu(t)(s+t-x)_+
      = integral_R T_mu(y) T_nu(x-y) dy.

Expanda as somas finitas; a integral por par é o comprimento de (x-t,s), ou zero. O integrando total é produto de duas funções 0/1, embora as medidas NÃO sejam probabilidades positivas. Pela simetria de mu*nu, a soma com (|s+t|-x)_+ é duas vezes a soma anterior para x>=0. Isso prova (1). A potência pura segue da mesma identidade tomando nu=delta_0; a=1 dá zero. A 136 já dá contraexemplos para três primos, de modo que não se pode iterar a conclusão sem informação sobre a cauda da convolução intermediária.

## 2. Cotas pontuais refinadas sob primorial

Seja L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H, janela aberta, Q_z=prod_{p<=z}p, z>=2. Denote U_2(Q_z;n)=H^-1 sum W Delta_+ sobre t=a²pq coprimos a Q_z, e U_ns a mesma soma restrita a a não livre de quadrados. Seja U_3sf a mesma soma restrita a a produto de exatamente três primos distintos. Reutilizando a entrada pontual 134(1), que vale em subconjuntos, obtemos

    U_ns << 1/(L² z^5 log z)+n^(-1/4000),                 (2)
    0 <= U_2-U_3sf << 1/(L² z^4 (log z)^2)+n^(-1/4000).  (3)

Para z~D L, (2) é O_D(L^-7/(log L)) e (3) é O_D(L^-6/(log L)^2). A ordem principal U_2~ em média da 136 NÃO é reduzida: a contribuição dos trios simples permanece.

Prova: para a<=n^.001, pq>=a², e se q>=a²p a localização da 134 garante Delta=0, mesmo em sobreposição. Se q<a²p, p>n/a²>a para n grande e q>p, portanto coprimalidade automática. Aplicar (1) mostra que toda contribuição positiva exige omega(a)>=3, não apenas Omega(a)>=3. A cauda a>n^.001 é O(n^-1/4000) pela 134. Para a pequeno, a prova pontual de 134(1), com D(a)=tau(a²), limita qualquer subconjunto definido por a por L^-2 sum D(a)(log a)^2/a² mais O(n^-1/4000).

Se a não é livre de quadrados e omega(a)>=3, escreva a=b r² s w para três primos distintos >z. Sobreconte todas as escolhas ordenadas, relaxando a distinção e a condição sobre b na majorante. D(a)<=45D(b) por submultiplicatividade; (log a)^2<=4[(log b)^2+4(log r)^2+(log s)^2+(log w)^2]. Defina C_j=sum_b D(b)(log b)^j/b², finitos para j=0,2, e P_{e,j}=sum_{p>z}(log p)^j/p^e. A série é majorada por constante vezes

    C_2 P_{4,0} P_{2,0}²
    + C_0 P_{4,2} P_{2,0}²
    + C_0 P_{4,0} P_{2,0} P_{2,2}.

Por Chebyshev/TNP e soma parcial, P_{e,0}<<_e 1/(z^(e-1)log z), P_{e,2}<<_e log z/z^(e-1), e=2,4. Assim a série é O(1/(z^5 log z)); resulta (2). Para a livre de quadrados com omega(a)>=4, sobreconte a=b r s w l, quatro primos >z. D(a)<=81D(b). Expandir a mesma desigualdade quadrática majoriza a série por O(C_2 P_{2,0}^4+C_0 P_{2,0}³ P_{2,2})=O(1/(z^4 (log z)^2)). Juntar (2) prova (3), pois log z/z é limitado para z>=2. O erro de potência de n é uniforme em z pela 134. Não se afirma uma assíntota pontual para o trio.

## 3. Fontes, testes e decisão

Conferidas visualmente as fontes primárias Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305, eq.1.1/1.4, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teor.9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf . Para k=2 a potência é y^(19/24)x^(1/12), coerente com 134(5). O argumento de interseção (1) é independente dessas fontes; (2) e (3) reutilizam a entrada de incidência 110/134, sem RH mas não auditada independentemente nesta rodada.

Código two_prime_power_tail_overlap_test.js, executado duas vezes em V8 com saída idêntica antes de criar a árvore. Testes de (1) em pesos inteiros artificiais: enumeram a convolução, todos os pontos de quebra não negativos e o comprimento da interseção das uniões de intervalos, de forma independente. Como as funções são lineares por partes, os pontos de quebra verificam todo o domínio das configurações testadas. Testes aritméticos em primos reais: exp(A) por enumeração de divisores e fórmula física por razões BigInt, sinal exato sem tolerância. p>a garante coprimalidade e pq>=a². Saída:

```json
{
  "configurations": 3600,
  "hingeChecks": 69172,
  "zero": 4260,
  "positiveLength": 64912,
  "arithmetic": 360,
  "strict": 360,
  "nulls": 0,
  "highExponents": 320
}
```

Nenhum teste certifica as estimativas assintóticas ou a entrada de incidência. Decisão: para a correção positiva semiprima, concentrar-se em trios simples e não em expoentes de dois primos. A melhora é somente no resto após separar a contribuição principal positiva, não na ordem de U_2 total, nem no termo principal de E_Q. Sem melhoria de R_Q, E_Q/H<2, certificação Lean, revisão independente ou reivindicação de novidade científica. Legendre e RH permanecem abertas. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
